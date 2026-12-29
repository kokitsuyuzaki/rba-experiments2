"""TRAPT (Zhang et al. 2025 Nat Commun) Fig. 2a (TF panel): reproduction from Supplementary Data 6 and own-mRNA comparison.

Usage: python -I analyze.py <natcomm_esm dir> <c017 run dir (KnockTF v1 matrices)> <out run dir> <repo root>
"""
import os
import sys

import numpy as np
import pandas as pd

esm, ktrun, out, repo = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
sys.path.insert(0, os.path.join(repo, "scripts"))
from rba2.selfmrna import oriented, paired_bootstrap, label_permutation_invariant  # noqa: E402
from scipy.stats import rankdata  # noqa: E402

SEED, B = 20261228, 2000
METH = ["TRAPT", "Lisa", "BART", "i-cisTarget", "ChEA3"]

sd1 = pd.read_excel(f"{esm}/MOESM4_ESM.xlsx", header=2)
s = sd1["TR Sample"].astype(str)
base = s.str.split("@").str[0]
TF = set(base[s.str.contains("Sample")])
ALL_TR = sorted(set(base))
sd6 = pd.read_excel(f"{esm}/MOESM9_ESM.xlsx", header=2)
src = pd.read_excel(f"{esm}/MOESM16_ESM.xlsx", sheet_name="Figure 2a-c", header=2)

meta = pd.read_csv(f"{ktrun}/kt_meta.tsv", sep="\t").set_index("sample_id")
lfc = pd.read_parquet(f"{ktrun}/kt_log2fc.parquet")
assert (sd6.DatasetID.isin(meta.index)).all()
assert (sd6.TF.values == meta.loc[sd6.DatasetID, "tf"].values).all()

# ---------------------------------------------------------------- reproduction
long = []
for d in ("up", "down"):
    t = sd6[["DatasetID", "TF"] + [f"{m}({d})" for m in METH]].copy()
    t.columns = ["sample_id", "tr"] + METH
    t["set"] = d
    long.append(t)
long = pd.concat(long, ignore_index=True)
for m in METH:
    long[m] = long[m].astype(float)
for m in METH:  # per-method multisets of (TR, rank) agree; joint rows are not aligned across methods in Source Data
    assert sorted(zip(long.tr, long[m])) == sorted(zip(src.tr, src[m].astype(float))), m
joint_equal = sorted(map(tuple, long[["tr"] + METH].values.tolist())) == sorted(map(tuple, src[["tr"] + METH].astype({m: float for m in METH}).values.tolist()))
tfp = long[long.tr.isin(TF)].copy()


def mrr(r):
    r = np.asarray(r, float)
    r = r[r <= 1500]
    return float(np.mean(1 / r))


rep = {}
cum = {m: [int((tfp[m] <= i).sum()) for i in range(1, 11)] for m in METH}
smax = 10 * max(max(v) for v in cum.values())
for m in METH:
    auc = float(np.trapezoid(cum[m], np.arange(10)) / smax)
    rep[m] = dict(mrr=mrr(tfp[m]), top10=int((tfp[m] <= 10).sum()), auc=round(auc, 3))
reported = {"TRAPT": dict(mrr=0.067, auc=0.643), "Lisa": dict(mrr=0.057), "BART": dict(mrr=0.038)}
rrows = []
for m in METH:
    for k, v in rep[m].items():
        rv = reported.get(m, {}).get(k, np.nan)
        rrows.append(dict(candidate_id="trapt", figure_panel="Fig. 2a (TF)", method=m, metric=k, reported=rv, reproduced=v,
                          tolerance=0.0005 if k == "mrr" else (0.0005 if k == "auc" else 0),
                          status=("match" if (pd.notna(rv) and abs(v - rv) <= 0.0005) else ("not_reported_in_text" if pd.isna(rv) else "mismatch")),
                          source="Supplementary Data 6 + Source Data Fig 2a-c (per-method multisets identical)"))
pd.DataFrame(rrows).to_csv(f"{out}/trapt_repro.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- own-mRNA
exps = list(sd6.DatasetID)


def build_own(expr, candidates):
    return expr.reindex(index=list(candidates), columns=exps)


own = build_own(lfc, ALL_TR)
truth = dict(zip(sd6.DatasetID, sd6.TF))
perm_ok = label_permutation_invariant(build_own, lfc, ALL_TR, truth)
K = len(ALL_TR)


def own_rank(direction):
    recs = []
    for e in exps:
        tf = truth[e]
        col = own[e]
        meas = col.dropna()
        n_un = K - len(meas)
        rec = dict(sample_id=e, tr=tf, k_measured=len(meas), n_unmeasured=n_un, tr_in_library=tf in ALL_TR,
                   true_measured=tf in meas.index)
        if tf in meas.index:
            v = oriented(meas.values, direction)
            r = float(rankdata(-v, method="average")[list(meas.index).index(tf)])
            rec.update(rank_meas=r, rank_cons=r + n_un)
        recs.append(rec)
    return pd.DataFrame(recs)


rows = []


def add(name, d, mcol, ocol, metric, role, notes, gcol="resample_pmid", resample="PMID", unit="gene set (experiment x up/down)"):
    d = d.dropna(subset=[mcol, ocol]).copy()
    g = meta.loc[d.sample_id, gcol].values
    if metric == "mrr":
        mv = np.where(d[mcol] <= 1500, 1 / d[mcol], np.nan)
        ov = np.where(d[ocol] <= 1500, 1 / d[ocol], np.nan)
        diff = pd.Series(mv - ov)
    else:
        mv = (d[mcol] <= 10).astype(float).values
        ov = (d[ocol] <= 10).astype(float).values
        diff = pd.Series(mv - ov)
    mean, lo, hi, ng = paired_bootstrap(diff, pd.Series(g), B=B, seed=SEED)
    rows.append(dict(candidate_id="trapt", paper="Zhang G et al. 2025 Nat Commun (TRAPT)", figure_panel="Fig. 2a (TF panel)",
                     panel_role=role, task="TR identification from top-500 up/down DEG sets (KnockTF v1 KD/KO)",
                     metric=("MRR (rank<=1500)" if metric == "mrr" else "top-10 rate"), eval_unit=unit, n_units=len(d), method=name,
                     method_value=float(np.nanmean(mv)), own_value=float(np.nanmean(ov)), diff=mean, ci_lo=lo, ci_hi=hi,
                     resample_unit=resample, n_resample_units=ng, comparison_class="different_input", run_type="additional_condition",
                     repro_status="TRAPT/Lisa/BART MRR reproduced exactly from SD6", n_original=int(len(tfp)), n_pair_common=len(d),
                     n_all_common=np.nan, notes=notes))


for direction, dlabel in [(-1, "own -Log2FC (KD direction)"), (0, "own |Log2FC|")]:
    o = own_rank(direction)
    o.to_csv(f"{out}/trapt_own_ranks_dir{direction}.tsv", sep="\t", index=False)
    d = tfp.merge(o, on=["sample_id", "tr"], how="left")
    prim = direction == -1
    for metric in ("mrr", "top10"):
        add("TRAPT", d, "TRAPT", "rank_cons", metric, "main" if prim and metric == "mrr" else "supp",
            f"{dlabel}; conservative own rank (unmeasured candidates placed above); candidates = 1,363 TRAPT TRs" +
            ("; PRIMARY (pre-specified)" if prim and metric == "mrr" else ""))
        add("TRAPT", d, "TRAPT", "rank_meas", metric, "supp", f"{dlabel}; optimistic own rank (rank among measured candidates)")
        d["rank_scaled"] = d.rank_meas * K / d.k_measured
        add("TRAPT", d, "TRAPT", "rank_scaled", metric, "supp",
            f"{dlabel}; POST-HOC exploratory: own rank among measured scaled to the full library (rank x {K}/k_measured); not used for the verdict")
    if prim:
        # (c) true TR unmeasured kept as last rank
        d2 = d.copy()
        d2["rank_cons_fill"] = d2.rank_cons.fillna(K)
        add("TRAPT", d2, "TRAPT", "rank_cons_fill", "mrr", "supp", f"{dlabel}; sensitivity (c): experiments with unmeasured true TR kept at own rank {K}")
        add("TRAPT", d, "TRAPT", "rank_cons", "mrr", "supp", f"{dlabel}; sensitivity (d): resampling by GEO series/ENCSR",
            gcol="resample_series", resample="GSE/ENCSR")
        lam = meta.loc[d.sample_id, "lambert_tf"].values
        add("TRAPT", d[lam], "TRAPT", "rank_cons", "mrr", "supp", f"{dlabel}; sensitivity (e): true TR is a Lambert TF")
        # experiment-level: TRAPT best of up/down vs own (one unit per experiment)
        e = d.groupby("sample_id").agg(TRAPT=("TRAPT", "min"), rank_cons=("rank_cons", "first")).reset_index()
        add("TRAPT", e, "TRAPT", "rank_cons", "mrr", "supp", f"{dlabel}; experiment level, TRAPT = better of up/down set (favours TRAPT)",
            unit="experiment")
        # other methods: original values beside own (candidate sets differ -> no paired diff)
        for m in ["Lisa", "BART", "i-cisTarget", "ChEA3"]:
            dd = d.dropna(subset=["rank_cons"])
            rows.append(dict(candidate_id="trapt", paper="Zhang G et al. 2025 Nat Commun (TRAPT)", figure_panel="Fig. 2a (TF panel)",
                             panel_role="supp", task="TR identification from top-500 up/down DEG sets (KnockTF v1 KD/KO)",
                             metric="MRR (rank<=1500)", eval_unit="gene set (experiment x up/down)", n_units=len(dd), method=m,
                             method_value=mrr(dd[m]), own_value=float(np.mean(np.where(dd.rank_cons <= 1500, 1 / dd.rank_cons, np.nan))),
                             diff=np.nan, ci_lo=np.nan, ci_hi=np.nan, resample_unit="", n_resample_units=np.nan,
                             comparison_class="different_input", run_type="reaggregated_author_output", repro_status="reproduced from SD6",
                             n_original=int(len(tfp)), n_pair_common=len(dd), n_all_common=np.nan,
                             notes=f"{dlabel}; own ranked among TRAPT's 1,363 TRs, not among {m}'s library -> no paired difference"))

res = pd.DataFrame(rows)
res.to_csv(f"{repo}/results/tables/r4_trapt_selfmrna.tsv", sep="\t", index=False)
o = own_rank(-1)
info = dict(n_tf_panel_sets=len(tfp), n_tf_panel_experiments=tfp.sample_id.nunique(), n_tf_panel_trs=tfp.tr.nunique(),
            n_library=K, n_TF_in_library=len(TF), label_permutation_invariant=bool(perm_ok),
            true_measured_tf_panel=int(o[o.sample_id.isin(tfp.sample_id)].true_measured.sum()),
            median_unmeasured_candidates=float(o.n_unmeasured.median()),
            own_in_down500_kt=int(meta.loc[tfp.sample_id.unique(), "own_in_down500"].sum()),
            own_in_up500_kt=int(meta.loc[tfp.sample_id.unique(), "own_in_up500"].sum()),
            sd6_vs_source_joint_rows_equal=bool(joint_equal), n_pmid=meta.loc[tfp.sample_id.unique(), "resample_pmid"].nunique())
pd.Series(info).to_csv(f"{out}/trapt_info.tsv", sep="\t", header=False)
print(rep)
print(info)
print(res[["metric", "method", "n_units", "method_value", "own_value", "diff", "ci_lo", "ci_hi", "notes"]].to_string())
