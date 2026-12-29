"""C017 (Lu et al. 2024 Brief Bioinform) round-4 own-mRNA analysis.

1) Reproduction of Fig. 6 from the distributed ranking lists (original dataset-level lists).
2) Own-mRNA (|Log2FC| of each candidate's own gene in the KnockTF limma table) and the set-membership baseline,
   scored with each method on the SAME narrowed candidate set (method's unique TRs that are measured in the table).
Usage: python -I analyze.py <ranking lists dir> <run dir (build_inputs outputs)> <repo root>
"""
import os
import sys

import numpy as np
import pandas as pd

rl_dir, run, repo = sys.argv[1:4]
sys.path.insert(0, os.path.join(repo, "scripts"))
from rba2.selfmrna import oriented, paired_bootstrap, label_permutation_invariant  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

METHODS = ["BART", "CHIPATLAS", "LISA", "TFEA", "MAGIC", "ENRICHR", "RCIS", "CHEA3", "CSCAN", "ICIS", "REG", "PSCAN", "HOMER"]
NAMES = dict(BART="BART", CHIPATLAS="ChIP-Atlas", LISA="Lisa", TFEA="TFEA.ChIP", MAGIC="MAGIC", ENRICHR="Enrichr",
             RCIS="RcisTarget", CHEA3="ChEA3", CSCAN="Cscan", ICIS="i-cisTarget", REG="RegulatorTrail", PSCAN="Pscan", HOMER="HOMER")
PROMOTED = ["BART", "CHIPATLAS", "LISA"]
SEED, B = 20261228, 2000

meta = pd.read_csv(f"{run}/kt_meta.tsv", sep="\t")
lfc = pd.read_parquet(f"{run}/kt_log2fc.parquet")
col2s = dict(zip(meta.column_id, meta.sample_id))
idx2s = {int(c.rsplit("_", 1)[1]): s for c, s in col2s.items()}  # ranking-list headers may spell the TR differently (e.g. NKX2.1 vs NKX2-1)
truth = dict(zip(meta.sample_id, meta.tf))
grp = dict(zip(meta.sample_id, meta.resample_pmid))
grp_series = dict(zip(meta.sample_id, meta.resample_series))
samples = list(meta.sample_id)

# top-G sets from the tables (same rule as the distributed lists, verified in build_mapping.py)
import glob  # noqa: E402
ext_kt = os.path.join(os.path.dirname(rl_dir.rstrip("/")), "knockTF/knockTF")
topsets = {}
for G in (200, 600, 1000):
    for c, s in col2s.items():
        f = f"{ext_kt}/knockTF_{G}/{c}_{G}.txt"
        topsets[(G, s)] = set(l.strip() for l in open(f) if l.strip())


REF_HEADER = list(pd.read_csv(f"{rl_dir}/knockTF_200/BART_RANK_200.csv", nrows=0).columns)


def col_to_sample(c, pos):
    """Headers are <TR>_<idx> in the same order in every file; MAGIC_RANK_200 has two mangled headers ('NKX2')
    -> fall back to the header at the same position in the reference file (checked: all other headers equal)."""
    tail = c.rsplit("_", 1)
    if len(tail) == 2 and tail[1].isdigit():
        return idx2s[int(tail[1])]
    return idx2s[int(REF_HEADER[pos].rsplit("_", 1)[1])]


def load_lists(m, G):
    x = pd.read_csv(f"{rl_dir}/knockTF_{G}/{m}_RANK_{G}.csv", dtype=str, low_memory=False)
    hdr = list(x.columns)
    if any(not (len(c.rsplit("_", 1)) == 2 and c.rsplit("_", 1)[1].isdigit()) for c in hdr):
        assert len(hdr) == len(REF_HEADER) and sum(a != b for a, b in zip(hdr, REF_HEADER)) <= 2, (m, G)
    return {col_to_sample(c, i): x[c].dropna().str.strip().tolist() for i, c in enumerate(hdr)}, len(x)


# ---------------------------------------------------------------- 1) reproduction (original definitions)
def orig_metrics(lists, padded_len):
    recs = []
    for s in samples:
        L = lists.get(s)
        tf = truth[s]
        if L is None:
            recs.append(dict(sample_id=s, rank=np.nan, n_rows=0)); continue
        rel = np.array([t == tf for t in L])
        r = float(np.argmax(rel) + 1) if rel.any() else np.nan
        rec = dict(sample_id=s, rank=r, n_rows=len(L), padded=padded_len)
        for K in (10, 50, 100):
            R = rel[:K]
            n = R.sum()
            prec = np.cumsum(R) / np.arange(1, len(R) + 1)
            rec[f"ap{K}"] = float((prec * R).sum() / n) if n else 0.0
            disc = 1 / np.log2(np.arange(2, len(R) + 2))
            rec[f"ndcg{K}"] = float((R * disc).sum() / disc[:n].sum()) if n else 0.0
        recs.append(rec)
    d = pd.DataFrame(recs)
    out = {}
    for K in (10, 50, 100):
        out[f"top{K}_count"] = int((d["rank"] <= K).sum())
        out[f"hit{K}"] = float((d["rank"] <= K).mean())
        out[f"mrr{K}"] = float(np.where(d["rank"] <= K, 1 / d["rank"], 0).mean())
        out[f"map{K}"] = float(d[f"ap{K}"].mean())
        out[f"ndcg{K}"] = float(d[f"ndcg{K}"].mean())
    for p in (1, 5, 10):
        out[f"top{p}pct_count_nrows"] = int((d["rank"] <= p / 100 * d.n_rows).sum())
        out[f"top{p}pct_count_padded"] = int((d["rank"] <= p / 100 * padded_len).sum())
    out["n_missing_true"] = int(d["rank"].isna().sum())
    out["n_lists"] = int((d.n_rows > 0).sum())
    return out, d


repro = []
orig_ranks = {}
for G in (200, 600, 1000):
    for m in METHODS:
        lists, plen = load_lists(m, G)
        o, d = orig_metrics(lists, plen)
        o.update(method=NAMES[m], G=G)
        repro.append(o)
        orig_ranks[(m, G)] = (lists, d)
repro = pd.DataFrame(repro)
repro.to_csv(f"{run}/c017_repro_all.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- 2) own-mRNA on narrowed candidate sets
def build_own(expr, candidates):
    """candidates x experiments own Log2FC (NaN if unmeasured). Labels are not used."""
    return expr.reindex(index=list(candidates))


all_cands = sorted(set().union(*[set(t) for m in METHODS for L in [load_lists(m, 200)[0]] for t in L.values()]))
own_all = build_own(lfc, all_cands)
perm_ok = label_permutation_invariant(build_own, lfc, all_cands, truth)

# coverage (a): share of each method's unique candidates measured per experiment
cov = []
for m in METHODS:
    lists = orig_ranks[(m, 200)][0]
    fr = []
    for s in samples:
        u = list(dict.fromkeys(lists.get(s, [])))
        if not u:
            continue
        fr.append(np.mean([pd.notna(lfc.at[g, s]) if g in lfc.index else False for g in u]))
    cov.append(dict(method=NAMES[m], median_frac_measured=np.median(fr), min=np.min(fr), max=np.max(fr), n=len(fr)))
cov = pd.DataFrame(cov)
cov.to_csv(f"{run}/c017_candidate_coverage.tsv", sep="\t", index=False)


def rank_in(scores: np.ndarray, idx: int, direction: int) -> float:
    v = oriented(scores, direction)
    return float(rankdata(-v, method="average")[idx])


def narrowed_ranks(m, G, direction=0, drop_zero=False, cand_override=None):
    lists = orig_ranks[(m, G)][0]
    recs = []
    for s in samples:
        tf = truth[s]
        u = list(dict.fromkeys(lists.get(s, [])))
        if cand_override is not None:
            u = [g for g in u if g in cand_override[s]]
        col = lfc[s]
        meas = [g for g in u if g in col.index and pd.notna(col[g]) and not (drop_zero and col[g] == 0)]
        rec = dict(sample_id=s, method=NAMES[m], G=G, k_list=len(u), k=len(meas), true_in=tf in meas)
        if tf in meas:
            i = meas.index(tf)
            rec["rank_method"] = float(i + 1)
            own = col[meas].values.astype(float)
            rec["rank_own"] = rank_in(own, i, direction)
            mem = np.array([1.0 if g in topsets[(G, s)] else 0.0 for g in meas])
            rec["rank_member"] = rank_in(mem, i, 1)
        recs.append(rec)
    return pd.DataFrame(recs)


def unit_metrics(r, k):
    """per-experiment metric values for rank r among k candidates."""
    return {"mrr100": np.where(r <= 100, 1 / r, 0.0), "mrr10": np.where(r <= 10, 1 / r, 0.0),
            "mrr50": np.where(r <= 50, 1 / r, 0.0), "hit10": (r <= 10).astype(float), "hit50": (r <= 50).astype(float),
            "hit100": (r <= 100).astype(float), "top1pct": (r <= 0.01 * k).astype(float),
            "top5pct": (r <= 0.05 * k).astype(float), "top10pct": (r <= 0.10 * k).astype(float),
            "scaled_rank": 1 - (r - 1) / np.maximum(k - 1, 1)}


rows = []
unit_tables = []


def summarize(d, label, baseline_col, role, task_note, group_map=grp, resample_name="PMID", extra_notes=""):
    d = d[d.true_in].copy()
    if d.empty:
        return
    mm = unit_metrics(d.rank_method.values, d.k.values)
    bb = unit_metrics(d[baseline_col].values, d.k.values)
    m = d.method.iloc[0]
    for met in ["mrr100", "mrr10", "mrr50", "hit10", "hit50", "hit100", "top1pct", "top5pct", "top10pct", "scaled_rank"]:
        diff = pd.Series(mm[met] - bb[met], index=d.sample_id.values)
        g = pd.Series([group_map[s] for s in d.sample_id], index=d.sample_id.values)
        mean, lo, hi, ng = paired_bootstrap(diff, g, B=B, seed=SEED)
        rows.append(dict(candidate_id="c017", paper="Lu Z et al. 2024 Brief Bioinform", figure_panel=f"Fig. 6 (G={d.G.iloc[0]})" if d.G.iloc[0] == 200 else f"Fig. 9 (G={d.G.iloc[0]})",
                         panel_role=role, task="TR identification from gene set (KnockTF v1 KD/KO)", metric=met, eval_unit="experiment",
                         n_units=len(d), method=m, method_value=float(np.mean(mm[met])), own_value=float(np.mean(bb[met])),
                         diff=mean, ci_lo=lo, ci_hi=hi, resample_unit=resample_name, n_resample_units=ng,
                         comparison_class="different_input", run_type="additional_condition", repro_status="see r4_c017_repro.tsv",
                         n_original=570, n_pair_common=len(d), n_all_common=np.nan, notes=f"{label}; {task_note}{extra_notes}"))


# primary + secondary: G=200, all 13 methods, abs direction, own and membership baselines
nr = {}
for m in METHODS:
    for G in (200, 600, 1000):
        d = narrowed_ranks(m, G, direction=0)
        nr[(m, G)] = d
        d.to_csv(f"{run}/c017_units_{m}_{G}.tsv", sep="\t", index=False)
        role = "main" if (G == 200 and m in PROMOTED) else "supp"
        summarize(d, "baseline=own |Log2FC|", "rank_own", role,
                  "candidates = method's unique TRs measured in the table; method and own re-ranked on the same set" +
                  ("; PRIMARY (pre-specified, metric mrr100)" if role == "main" else ""))
        if G == 200:
            summarize(d, "baseline=set membership (own gene in top-G set; same input as methods)", "rank_member", "supp",
                      "membership baseline uses only the gene set the methods receive")

# sensitivity: direction -1 (KD), drop exact zeros, Lambert-TF experiments, series resampling
lam = dict(zip(meta.sample_id, meta.lambert_tf))
for m in PROMOTED:
    d = narrowed_ranks(m, 200, direction=-1)
    summarize(d, "baseline=own -Log2FC (KD direction)", "rank_own", "supp", "sensitivity (a)")
    d = narrowed_ranks(m, 200, direction=0, drop_zero=True)
    summarize(d, "baseline=own |Log2FC|, exact-zero Log2FC candidates dropped for all", "rank_own", "supp", "sensitivity (c)")
    d = nr[(m, 200)]
    summarize(d[d.sample_id.map(lam)], "baseline=own |Log2FC|, perturbed regulator is a Lambert TF", "rank_own", "supp", "sensitivity (d)")
    summarize(d, "baseline=own |Log2FC|", "rank_own", "supp", "sensitivity (e) resampling by GEO series/ENCSR",
              group_map=grp_series, resample_name="GSE/ENCSR")

# all-method-common (3 promoted): candidate intersection, experiments where truth is in all
inter = {}
for s in samples:
    sets = [set(orig_ranks[(m, 200)][0].get(s, [])) for m in PROMOTED]
    inter[s] = set.intersection(*sets)
common = {}
for m in PROMOTED:
    common[m] = narrowed_ranks(m, 200, direction=0, cand_override=inter)
ok = set.intersection(*[set(common[m].loc[common[m].true_in, "sample_id"]) for m in PROMOTED])
for m in PROMOTED:
    d = common[m][common[m].sample_id.isin(ok)]
    summarize(d, "baseline=own |Log2FC|; ALL-COMMON set (candidates = intersection of BART/ChIP-Atlas/Lisa TRs, measured)",
              "rank_own", "supp", f"all-method-common: {len(ok)} experiments")
res = pd.DataFrame(rows)
for m in PROMOTED:
    res.loc[res.notes.str.contains("PRIMARY") & (res.method == NAMES[m]), "n_all_common"] = len(ok)
os.makedirs(f"{repo}/results/tables", exist_ok=True)
res.to_csv(f"{repo}/results/tables/r4_c017_selfmrna.tsv", sep="\t", index=False)

# own-mRNA standalone values on all-common set + leader check
lead = res[(res.metric == "mrr100") & res.notes.str.contains("ALL-COMMON")][["method", "method_value", "own_value", "diff", "ci_lo", "ci_hi", "n_units"]]
lead.to_csv(f"{run}/c017_allcommon_mrr100.tsv", sep="\t", index=False)

# input-information measures (request 1)
info = dict(
    n_experiments=570, n_regulators=meta.tf.nunique(),
    n_regulators_lambert_tf=meta.loc[meta.lambert_tf, "tf"].nunique(),
    n_experiments_lambert_tf=int(meta.lambert_tf.sum()),
    own_row_present=int(meta.own_measured.sum()), own_row_present_frac=float(meta.own_measured.mean()),
    own_exact_zero=int(meta.own_exact_zero.sum()),
    own_in_top200=int(meta.own_in_top200_absfc.sum()), own_in_top600=int(meta.own_in_top600_absfc.sum()),
    own_in_top1000=int(meta.own_in_top1000_absfc.sum()),
    own_in_top200_frac=float(meta.own_in_top200_absfc.mean()), own_in_top600_frac=float(meta.own_in_top600_absfc.mean()),
    own_in_top1000_frac=float(meta.own_in_top1000_absfc.mean()),
    own_log2fc_negative=int((meta.own_log2fc < 0).sum()), own_log2fc_le_minus1=int((meta.own_log2fc <= -1).sum()),
    label_permutation_invariant=bool(perm_ok))
pd.Series(info).to_csv(f"{run}/c017_input_info.tsv", sep="\t", header=False)
print(info)
print(cov.to_string())
print(repro[repro.G == 200][["method", "top10_count", "top50_count", "top100_count", "hit10", "mrr10", "mrr50", "mrr100",
                              "top1pct_count_nrows", "top1pct_count_padded", "top5pct_count_padded", "top10pct_count_padded", "n_missing_true"]].to_string())
print(res[(res.metric == "mrr100")][["figure_panel", "method", "n_units", "method_value", "own_value", "diff", "ci_lo", "ci_hi", "notes"]].to_string())
