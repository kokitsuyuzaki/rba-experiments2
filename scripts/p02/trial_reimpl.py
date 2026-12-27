"""02 CollecTRI KnockTF benchmark — independent re-implementation (decoupler-py 2.x ULM + own mcAUROC).
run_type = independent_reimpl. Official decoupler 1.2.0 rerun is separate (official_rerun).
Usage: python trial_reimpl.py OUTDIR
"""
import sys, json, hashlib, numpy as np, pandas as pd, decoupler as dc
from sklearn.metrics import roc_auc_score, average_precision_score
OUT = sys.argv[1]
Z = "/data/rba2/raw/p02/zenodo_7035528/"; C = "/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv"
meta = pd.read_csv(Z + "knockTF_meta.csv", index_col=0)
mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0)
assert (mat.index == meta.index).all()
msk = meta["logFC"] < -1                                   # code rule (02_benchmark.ipynb cell 9)
meta, mat = meta[msk], mat[msk]
print("filtered", mat.shape, meta["TF"].nunique())
net = pd.read_csv(C)[["source", "target", "weight"]]
mat = mat.fillna(0)  # NOTE: check official handling of NaN (decoupler 1.2.0 benchmark) -- recorded as open
res = {}
def run(net, label):
    adata_like = mat
    es = dc.mt.ulm(data=adata_like, net=net, tmin=5, verbose=False)
    est = es[0] if isinstance(es, tuple) else es
    est = est.loc[:, est.columns]
    # f_expr: keep experiments whose TF is a source with >= tmin targets
    keep = meta["TF"].isin(est.columns)
    E = -1 * est[keep]                                      # sign=-1 (knockdown)
    y = pd.DataFrame(0, index=E.index, columns=E.columns)
    for i, tf in meta.loc[keep, "TF"].items():
        y.loc[i, tf] = 1
    s, t = E.to_numpy().ravel(), y.to_numpy().ravel()
    ok = ~np.isnan(s); s, t = s[ok], t[ok]
    rng = np.random.default_rng(42)
    pos, neg = np.where(t == 1)[0], np.where(t == 0)[0]
    aucs, aps = [], []
    for _ in range(1000):
        idx = np.r_[pos, rng.choice(neg, len(pos), replace=True)]
        aucs.append(roc_auc_score(t[idx], s[idx])); aps.append(average_precision_score(t[idx], s[idx]))
    r = dict(n_exp=int(keep.sum()), n_tf_eval=int(meta.loc[keep, "TF"].nunique()), n_sources=E.shape[1],
             auroc_full=float(roc_auc_score(t, s)), mc_auroc_median=float(np.median(aucs)),
             mc_ap_median=float(np.median(aps)))
    res[label] = r; print(label, r)
    return E, y
E, y = run(net, "CollecTRI_zenodo8192729")
E.to_csv(f"{OUT}/ulm_collectri_scores.csv.gz"); y.to_csv(f"{OUT}/labels_collectri.csv.gz")
json.dump(res, open(f"{OUT}/summary.json", "w"), indent=1)
