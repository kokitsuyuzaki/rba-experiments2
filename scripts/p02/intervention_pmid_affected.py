"""02 route-A approximate removal: change and random-removal control on (a) experiments whose perturbed TF lost >=1 edge
("affected") and (b) all experiments, on the same fixed experiments. Same removal rule, same random scheme and seed
(numpy default_rng(2026), R=20) as intervention_pmid.py, so random edge sets are identical; only per-experiment outputs are added.
Metric: per-experiment scaled rank of the perturbed TF among the sources common to all arms; mean over the subset.
run_type: additional_condition. Output: results/tables/p02_pmid_removal_affected.tsv."""
import sys, re, pathlib, numpy as np, pandas as pd, decoupler as dc
ROOT = pathlib.Path(__file__).resolve().parents[2]
Z = "/data/rba2/raw/p02/zenodo_7035528/"
meta = pd.read_csv(Z + "knockTF_meta.csv", index_col=0); mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0)
msk = meta["logFC"] < -1; meta, mat = meta[msk], mat[msk].fillna(0)
net = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")
net["pm"] = net["references"].fillna("").map(lambda s: frozenset(re.findall(r"CollecTRI:(\d+)", s)))
evp = set(meta["Pubmed.ID"].astype(str).str.replace(r"\.0$", "", regex=True))
touched = net["pm"].map(lambda p: bool(p & evp)); drop = touched & net["pm"].map(lambda p: len(p - evp) == 0)
sc = lambda n: (lambda e: e[0] if isinstance(e, tuple) else e)(dc.mt.ulm(data=mat, net=n[["source", "target", "weight"]], tmin=5, verbose=False))
def srank(est, src):
    out = {}
    for i, tf in meta["TF"].items():
        if tf in src:
            v = -est.loc[i, src]; r = v.rank(ascending=False)[tf]; out[i] = (len(v) - r) / (len(v) - 1)
    return pd.Series(out)
O = sc(net); A = sc(net[~drop]); per_tf = net[drop].groupby("source").size()
rng = np.random.default_rng(2026); pool = net[~touched]; RS = []
for rep in range(20):
    idx = []
    for tf, k in per_tf.items():
        cand = pool.index[pool["source"] == tf]; idx += list(rng.choice(cand, min(k, len(cand)), replace=False))
    RS.append(sc(net.drop(index=idx)))
src = sorted(set(O.columns) & set(A.columns).intersection(*[set(r.columns) for r in RS]))
sO, sA = srank(O, src), srank(A, src); I = sorted(set(sO.index) & set(sA.index))
aff = [i for i in I if meta.loc[i, "TF"] in per_tf.index]
rows = []
for name, sub in [("affected_TF_lost_edge", aff), ("all_experiments", I)]:
    d = (sO[sub] - sA[sub]); rd = [float((sO[sub] - srank(r, src)[sub]).mean()) for r in RS]
    rows.append(dict(run_type="additional_condition", subset=name, n_experiments=len(sub), n_tfs=meta.loc[sub, "TF"].nunique(),
                     n_sources=len(src), mean_scaled_rank_O=float(sO[sub].mean()), mean_scaled_rank_A=float(sA[sub].mean()),
                     delta_O_minus_A=float(d.mean()), random_delta_median=float(np.median(rd)), random_delta_min=float(min(rd)), random_delta_max=float(max(rd)),
                     n_random=len(rd), n_edges_removed=int(drop.sum()), n_tfs_losing_edges=int(len(per_tf))))
T = pd.DataFrame(rows); T.to_csv(ROOT / "results/tables/p02_pmid_removal_affected.tsv", sep="\t", index=False, float_format="%.5f"); print(T.to_string())
