"""02 A-route intervention (approximate, run_type=additional_condition):
Remove the PMIDs of ALL 388 evaluation experiments from CollecTRI evidence (fold-wide rule, all TFs);
edges with no remaining PMID are dropped; signs of surviving edges kept as published (approximation:
the official sign pipeline is not re-run here -> recorded). Evaluate on fixed I = experiments scorable in O
and in the intervention. Negative control: drop the same number of edges per TF, chosen at random among
edges NOT citing evaluation PMIDs (degree-matched by TF), R repetitions.
"""
import sys, re, json, numpy as np, pandas as pd, decoupler as dc
from sklearn.metrics import roc_auc_score
OUT = sys.argv[1]; R = int(sys.argv[2]) if len(sys.argv) > 2 else 20
Z = "/data/rba2/raw/p02/zenodo_7035528/"
meta = pd.read_csv(Z + "knockTF_meta.csv", index_col=0); mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0)
msk = meta["logFC"] < -1; meta, mat = meta[msk], mat[msk].fillna(0)
net = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")
net["pm"] = net["references"].fillna("").map(lambda s: frozenset(re.findall(r"CollecTRI:(\d+)", s)))
evp = set(meta["Pubmed.ID"].astype(str).str.replace(r"\.0$", "", regex=True))
net["pm_after"] = net["pm"].map(lambda p: p - evp)
touched = net["pm"].map(lambda p: bool(p & evp))
drop = touched & (net["pm_after"].map(len) == 0)
print("edges citing eval PMIDs", int(touched.sum()), "dropped (no other PMID)", int(drop.sum()))

def scores(n):
    est = dc.mt.ulm(data=mat, net=n[["source", "target", "weight"]], tmin=5, verbose=False)
    return est[0] if isinstance(est, tuple) else est

def per_exp(est):
    """per-experiment: score of the perturbed TF (sign -1) and scaled rank among sources; plus pooled vectors"""
    rows = {}
    for i, tf in meta["TF"].items():
        if tf in est.columns:
            v = -est.loc[i]
            r = v.rank(ascending=False, method="average")[tf]; k = v.notna().sum()
            rows[i] = dict(tf=tf, s=v[tf], scaled_rank=(k - r) / (k - 1))
    return pd.DataFrame(rows).T

def pooled_auroc(est, I, rng_seed=42, iters=1000):
    E = -est.loc[I]; y = np.zeros(E.shape)
    cols = list(E.columns)
    for j, i in enumerate(I): y[j, cols.index(meta.loc[i, "TF"])] = 1
    s, t = E.to_numpy().ravel(), y.ravel(); ok = ~np.isnan(s); s, t = s[ok], t[ok]
    rng = np.random.default_rng(rng_seed); pos, neg = np.where(t == 1)[0], np.where(t == 0)[0]
    a = [roc_auc_score(t[np.r_[pos, q]], s[np.r_[pos, q]]) for q in (rng.choice(neg, len(pos)) for _ in range(iters))]
    return float(np.median(a)), float(roc_auc_score(t, s))

O = scores(net); A = scores(net[~drop])
pO, pA = per_exp(O), per_exp(A)
I = sorted(set(pO.index) & set(pA.index)); lost = sorted(set(pO.index) - set(pA.index))
# candidate set: sources present in both (so that negatives are comparable)
src = sorted(set(O.columns) & set(A.columns))
res = dict(n_O=len(pO), n_A=len(pA), n_I=len(I), n_lost=len(lost),
           O=pooled_auroc(O[src], I), A=pooled_auroc(A[src], I),
           O_mean_scaled_rank=float(pO.loc[I, "scaled_rank"].mean()), A_mean_scaled_rank=float(pA.loc[I, "scaled_rank"].mean()))
# random degree-matched removal
per_tf = net[drop].groupby("source").size()
rng = np.random.default_rng(2026); rnd = []
pool = net[~touched]
for rep in range(R):
    idx = []
    for tf, k in per_tf.items():
        cand = pool.index[pool["source"] == tf]
        idx += list(rng.choice(cand, min(k, len(cand)), replace=False))
    Rn = scores(net.drop(index=idx)); pR = per_exp(Rn)
    IR = sorted(set(I) & set(pR.index))
    rnd.append(dict(rep=rep, mc_auroc=pooled_auroc(Rn[src], IR)[0] if set(src) <= set(Rn.columns) else np.nan,
                    mean_scaled_rank=float(pR.loc[IR, "scaled_rank"].mean()), n_I=len(IR)))
res["random"] = rnd
json.dump(res, open(f"{OUT}/intervention_pmid.json", "w"), indent=1, default=float)
pO.join(pA, rsuffix="_A").to_csv(f"{OUT}/intervention_pmid_per_exp.csv")
print(json.dumps({k: v for k, v in res.items() if k != "random"}, default=float))
print("random mc_auroc:", np.round([r["mc_auroc"] for r in rnd], 4), "scaled_rank:", np.round([r["mean_scaled_rank"] for r in rnd], 4))
