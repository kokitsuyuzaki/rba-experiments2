"""02 H3/H4: CollecTRI vs DoRothEA ABC on a COMMON support (same experiments, same candidate TF set = sources in both nets).
ulm (decoupler-py 2.1.1, identical to official ulm_estimate). Pooled AUROC + mc median; per-experiment scaled rank;
study(PMID)-level bootstrap of the difference. run_type = additional_condition."""
import sys, numpy as np, pandas as pd, decoupler as dc, json
from sklearn.metrics import roc_auc_score
OUT = sys.argv[1]; Z = "/data/rba2/raw/p02/zenodo_7035528/"; N = "/data/rba2/raw/p02/networks/"
meta = pd.read_csv(Z + "knockTF_meta.csv", index_col=0); mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0)
msk = meta["logFC"] < -1; meta, mat = meta[msk], mat[msk].fillna(0)
nets = {"CollecTRI": pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv"), "DoRothEA_ABC": pd.read_csv(N + "filtered_dorothea_ABC.csv")}
S = {}
for k, n in nets.items():
    e = dc.mt.ulm(data=mat, net=n[["source", "target", "weight"]], tmin=5, verbose=False); S[k] = -(e[0] if isinstance(e, tuple) else e)
own = {k: [i for i in meta.index if meta.loc[i, "TF"] in s.columns] for k, s in S.items()}
src = sorted(set(S["CollecTRI"].columns) & set(S["DoRothEA_ABC"].columns))
I = [i for i in meta.index if meta.loc[i, "TF"] in src]
def pooled(s, rows, cols):
    E = s.loc[rows, cols].to_numpy(); y = np.zeros_like(E)
    for j, i in enumerate(rows): y[j, cols.index(meta.loc[i, "TF"])] = 1
    return roc_auc_score(y.ravel(), E.ravel())
def srank(s, rows, cols):
    out = {}
    for i in rows:
        v = s.loc[i, cols]; r = v.rank(ascending=False)[meta.loc[i, "TF"]]; out[i] = (len(v) - r) / (len(v) - 1)
    return pd.Series(out)
res = dict(n_own={k: len(v) for k, v in own.items()}, n_sources_own={k: S[k].shape[1] for k in S}, n_common_exp=len(I),
           n_common_tf=len(set(meta.loc[I, "TF"])), n_common_sources=len(src))
for k in S:
    res[f"{k}_own_pooled_auroc"] = pooled(S[k], own[k], list(S[k].columns))
    res[f"{k}_common_pooled_auroc"] = pooled(S[k], I, src)
sr = {k: srank(S[k], I, src) for k in S}
d = sr["CollecTRI"] - sr["DoRothEA_ABC"]
st = meta.loc[I, "Pubmed.ID"].astype(str).values; us = np.unique(st); rng = np.random.default_rng(11); b = []
for _ in range(2000):
    pick = rng.choice(us, len(us)); idx = np.concatenate([np.where(st == u)[0] for u in pick]); b.append(d.values[idx].mean())
res.update(scaled_rank_mean={k: float(v.mean()) for k, v in sr.items()}, diff_scaled_rank=float(d.mean()), diff_ci=[float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))],
           frac_collectri_better=float((d > 0).mean()), frac_tie=float((d == 0).mean()), n_studies=int(len(us)))
pd.DataFrame(sr).assign(tf=meta.loc[I, "TF"]).to_csv(f"{OUT}/common_set_scaled_rank.tsv", sep="\t")
json.dump(res, open(f"{OUT}/common_set.json", "w"), indent=1, default=float); print(json.dumps(res, indent=1, default=float))
