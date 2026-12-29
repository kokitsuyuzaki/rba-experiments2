"""C013 (Minaeva et al. 2025, Fig. 2C): reproduce the KnockTF regulon benchmark per cell line and add the own-mRNA baseline.

    NUMBA_NUM_THREADS=4 nice -n 10 /data/conda/envs/rba2-c013-dcp15/bin/python scripts/r4/c013/run_benchmark.py NETDIR OUTDIR

Original code path (benchmark/benchmark_with_decoupler_{cell}_comparison.py, decoupler 1.5.0):
  dc.benchmark(mat, obs, nets, perturb='TF', sign=-1, decouple_kws={net: {'min_n': 5 (RegNet 11 in MCF7), 'weight': None}})
  defaults: metrics auroc/auprc/mcauroc/mcauprc, by='experiment' (pooled experiments x sources), n_iter=1000, seed=42, pi0=0.5,
  min_exp=5 (HepG2: 2). Figure value = mean over the 1000 MC iterations of consensus_estimate.
Here the per-net internals of dc.benchmark (_benchmark) are replayed step by step (same functions, same order) so that the
estimates, obs and the sign-adjusted matrix can be kept. Reproduction check: values equal to dc.benchmark() and to Zenodo 13861224.

Own-mRNA score of candidate s in experiment e = value of gene s in the sign-adjusted matrix the methods receive (= -logFC, KnockTF
is all knockdown/knockout; higher = more perturbed). Built from the matrix only (no labels; permutation test below).
Candidates whose own gene is not a matrix column are dropped for ALL methods (count kept); experiments whose TF is then not a
candidate are dropped. Values: 'original' = authors' sets, 'pair' = after own-gene filter (same sets for method and own).
Conditions: authors_selection (TF logFC < -1), selection_removed (all experiments of the cell line), excluded_only (logFC >= -1).
run_type: official code path re-executed (official_rerun) for 'original'; additional_condition for own-mRNA / selection removed.
"""
import sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c013_common import own_matrix, study_key
import decoupler as dc
from decoupler.benchmark import format_benchmark_inputs, get_performances
from decoupler.utils_benchmark import adjust_sign
from decoupler.decouple import decouple

NETDIR, OUT = sys.argv[1], sys.argv[2]
ONLY = sys.argv[3].split(",") if len(sys.argv) > 3 else None   # optional cell subset (parallel runs); summary_<cells>.tsv
SUMF = f"summary_{'_'.join(ONLY)}.tsv" if ONLY else "summary.tsv"
os.makedirs(OUT, exist_ok=True)
Z = "/data/rba2/raw/p02/zenodo_7035528/"
MAT = pd.read_csv(Z + "knockTF_expr.csv", index_col=0)
META = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
NETS = ["S2Mb", "M2Kb", "S100Kb", "M100Kb", "ChIP-Atlas", "CollecTri", "Dorothea", "RegNet", "TRRUST"]
EXTRA = ["CollecTri_z8192729"]   # sensitivity (d): 02's CollecTRI release, restricted to the same common TFs
CELLS = {"K562": dict(min_exp=5, regnet_min_n=5), "MCF7": dict(min_exp=5, regnet_min_n=11), "HepG2": dict(min_exp=2, regnet_min_n=5)}
METRICS = ["auroc", "auprc", "mcauroc", "mcauprc"]


def load_net(cell, name):
    if name == "CollecTri_z8192729":
        tfs = set(pd.read_csv(f"{NETDIR}/{cell}__common_tfs.txt", header=None)[0])
        n = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")[["source", "target"]]
        return n[n.source.isin(tfs)]
    return pd.read_csv(f"{NETDIR}/{cell}__{name}.tsv.gz", sep="\t")


def run_net(mat, obs, net, min_n):
    kws = {"source": "source", "target": "target", "weight": None, "min_n": min_n}
    m, o, v, n, g = format_benchmark_inputs(mat, obs, "TF", -1, net, None, "experiment", f_expr=True, f_srcs=False,
                                            verbose=False, use_raw=True, decouple_kws=kws)
    m = adjust_sign(m, o["sign"].values); o["sign"] = 1
    res = decouple([m, o.index, v.index], n, source="source", target="target", weight="weight", min_n=min_n, verbose=False)
    res = {k: r for k, r in res.items() if "_pvals" not in k}
    return res, o, pd.DataFrame(np.asarray(m), index=o.index, columns=v.index)



def perf_mean(res, o, min_exp, n_iter=1000, seed=42):
    df = get_performances(res, o, None, "experiment", METRICS, min_exp=min_exp, n_iter=n_iter, seed=seed)
    out = df.groupby(["method", "metric"])["score"].mean().unstack()
    return out


def long_table(res, o, keep_src):
    srcs = list(keep_src)
    rows = []
    tf = o["perturb"]
    for e in next(iter(res.values())).index:
        d = pd.DataFrame({"experiment": e, "source": srcs, "grt": [1.0 if s == tf[e] else 0.0 for s in srcs]})
        for k, r in res.items():
            d[k.replace("_estimate", "").replace("ownmrna", "own")] = r.loc[e, srcs].values
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def scaled_rank(lt, col):
    """per experiment: scaled rank of the true TF among candidates (1 = top, 0 = bottom), average ties, NaN-aware."""
    from scipy.stats import rankdata
    out = {}
    for e, d in lt.groupby("experiment"):
        d = d.dropna(subset=[col])
        if d.grt.sum() != 1 or len(d) < 2:
            out[e] = np.nan; continue
        r = rankdata(-d[col].values, method="average")[np.where(d.grt.values == 1)[0][0]]
        out[e] = (len(d) - r) / (len(d) - 1)
    return pd.Series(out)


if __name__ == "__main__":
    summary, repro = [], []
    sel = META["logFC"] < -1
    for cell, cfg in CELLS.items():
        if ONLY and cell not in ONLY:
            continue
        cm = META["Biosample.Name"] == cell
        conds = {"authors_selection": sel & cm, "selection_removed": cm, "excluded_only": (~sel) & cm}
        for cname, msk in conds.items():
            mat, obs = MAT[msk], META[msk]
            per_net = {}
            for name in NETS + EXTRA:
                ck = f"{OUT}/cache/{cell}_{cname}_{name}.pkl"
                if os.path.exists(ck):   # resume after interruption (same code, same inputs)
                    per_net[name], row = pd.read_pickle(ck)
                    summary.append(row); continue
                net = load_net(cell, name)
                min_n = cfg["regnet_min_n"] if name == "RegNet" else 5
                res, o, sm = run_net(mat, obs, net, min_n)
                srcs = list(res["consensus_estimate"].columns)
                n_exp0 = len(o)
                orig = perf_mean(res, o, cfg["min_exp"]) if n_exp0 >= cfg["min_exp"] else None
                om = own_matrix(sm, srcs)
                # label independence: own values equal the sign-adjusted KnockTF rows built without any label-based filtering
                full = own_matrix(-MAT[msk].astype(np.float32), srcs)
                assert np.allclose(full.loc[om.index].to_numpy(float), om.to_numpy(float), equal_nan=True), "own matrix differs from label-free build"
                keep = [s for s in srcs if om[s].notna().all()]
                ok = o["perturb"].isin(keep)
                res_p = {k: r.loc[ok, keep] for k, r in res.items()}
                res_p["ownmrna_estimate"] = om.loc[ok, keep]
                o_p = o.loc[ok]
                pair = perf_mean(res_p, o_p, cfg["min_exp"]) if len(o_p) >= cfg["min_exp"] else None
                lt = long_table(res_p, o_p, keep)
                lt["TF"] = lt.experiment.map(META["TF"]); lt["Pubmed.ID"] = lt.experiment.map(META["Pubmed.ID"].astype(str))
                lt["Profile.ID"] = lt.experiment.map(META["Profile.ID"]); lt["Data.Source"] = lt.experiment.map(META["Data.Source"])
                lt.to_csv(f"{OUT}/long_{cell}_{cname}_{name}.tsv.gz", sep="\t", index=False)
                per_net[name] = dict(res=res, o=o, om=om, srcs=srcs)
                row = dict(cell=cell, condition=cname, net=name, n_exp_original=n_exp0, n_src_original=len(srcs),
                           n_src_own_absent=len(srcs) - len(keep), n_exp_pair=int(ok.sum()), n_src_pair=len(keep),
                           n_tf_pair=o_p["perturb"].nunique(), frac_exact_zero_own=float((res_p["ownmrna_estimate"] == 0).to_numpy().mean()) if len(o_p) else np.nan)
                for setname, p in (("original", orig), ("pair", pair)):
                    if p is None:
                        continue
                    for meth in p.index:
                        for k in METRICS:
                            row[f"{setname}__{meth.replace('_estimate', '')}__{k}"] = float(p.loc[meth, k])
                summary.append(row)
                os.makedirs(f"{OUT}/cache", exist_ok=True); pd.to_pickle((per_net[name], row), ck)
                print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items() if "consensus" in k or "own" in k or k in ("cell", "condition", "net", "n_exp_original", "n_exp_pair", "n_src_pair")}), flush=True)
            # all-method-common set (the 9 original nets): candidates kept in every net, experiments evaluated by every net
            common_src = set.intersection(*[set(s for s in per_net[n]["srcs"] if per_net[n]["om"][s].notna().all()) for n in NETS])
            common_exp = set.intersection(*[set(per_net[n]["o"].index) for n in NETS])
            common_exp = sorted(e for e in common_exp if META.loc[e, "TF"] in common_src)
            cs = sorted(common_src)
            row = dict(cell=cell, condition=cname, net="ALL_COMMON", n_exp_pair=len(common_exp), n_src_pair=len(cs))
            if len(common_exp) >= cfg["min_exp"]:
                res_c = {f"{n}_estimate": per_net[n]["res"]["consensus_estimate"].loc[common_exp, cs] for n in NETS}
                res_c["ownmrna_estimate"] = per_net["M2Kb"]["om"].loc[common_exp, cs]
                o_c = per_net["M2Kb"]["o"].loc[common_exp]
                pc = perf_mean(res_c, o_c, cfg["min_exp"])
                for meth in pc.index:
                    for k in METRICS:
                        row[f"common__{meth.replace('_estimate', '')}__{k}"] = float(pc.loc[meth, k])
                lt = long_table(res_c, o_c, cs); lt["Pubmed.ID"] = lt.experiment.map(META["Pubmed.ID"].astype(str))
                lt["Profile.ID"] = lt.experiment.map(META["Profile.ID"]); lt["Data.Source"] = lt.experiment.map(META["Data.Source"])
                lt.to_csv(f"{OUT}/long_{cell}_{cname}_ALL_COMMON.tsv.gz", sep="\t", index=False)
            summary.append(row)
            print(json.dumps({k: v for k, v in row.items() if not isinstance(v, float) or "consensus" in k or "own" in k or "M2Kb" in k}, default=float), flush=True)
            pd.DataFrame(summary).to_csv(f"{OUT}/{SUMF}", sep="\t", index=False)
    pd.DataFrame(summary).to_csv(f"{OUT}/{SUMF}", sep="\t", index=False)
