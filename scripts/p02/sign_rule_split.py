"""02 selection audit: sign-rule choice made on the evaluation set. Study(PMID)-level split-half:
choose the best variant on half A (pooled AUROC, ulm), evaluate chosen vs published rule on half B. 200 splits.
run_type = additional_condition. Scorer decoupler-py 2.1.1 ulm (identical to official ulm_estimate, see r02_official_v120)."""
import sys, json, numpy as np, pandas as pd, decoupler as dc
from sklearn.metrics import roc_auc_score
OUT = sys.argv[1]; Z = "/data/rba2/raw/p02/zenodo_7035528/"
meta = pd.read_csv(Z + "knockTF_meta.csv", index_col=0); mat = pd.read_csv(Z + "knockTF_expr.csv", index_col=0)
msk = meta["logFC"] < -1; meta, mat = meta[msk], mat[msk].fillna(0)
c = pd.read_csv("/data/rba2/raw/literature/02/zenodo_8192729/CollecTRI_regulons.csv")
ag = c.copy(); ag["weight"] = 1
pm = c.copy(); pm["weight"] = pm["weight"].where(pm["sign_decision"].isin(["PMID"]), 1)
rep = c.copy(); rep["weight"] = rep["weight"].where(rep["sign_decision"] != "default activation", -1)
V = {"published": c, "agnostic": ag, "PMID_only": pm, "default_repression": rep}
S = {}
for k, n in V.items():
    e = dc.mt.ulm(data=mat, net=n[["source", "target", "weight"]], tmin=5, verbose=False); S[k] = -(e[0] if isinstance(e, tuple) else e)
src = sorted(set.intersection(*[set(s.columns) for s in S.values()]))
I = [i for i in meta.index if meta.loc[i, "TF"] in src]
def auc(s, rows):
    E = s.loc[rows, src].to_numpy(); y = np.zeros_like(E)
    for j, i in enumerate(rows): y[j, src.index(meta.loc[i, "TF"])] = 1
    return roc_auc_score(y.ravel(), E.ravel())
study = meta.loc[I, "Pubmed.ID"].astype(str).values; us = np.unique(study)
rng = np.random.default_rng(7); out = []
for r in range(200):
    A = set(rng.choice(us, len(us) // 2, replace=False))
    ia = [i for i, s in zip(I, study) if s in A]; ib = [i for i, s in zip(I, study) if s not in A]
    sa = {k: auc(s, ia) for k, s in S.items()}; best = max(sa, key=sa.get)
    out.append(dict(split=r, chosen=best, auc_B_chosen=auc(S[best], ib), auc_B_published=auc(S["published"], ib), n_A=len(ia), n_B=len(ib)))
D = pd.DataFrame(out); D.to_csv(f"{OUT}/sign_rule_split.tsv", sep="\t", index=False)
full = {k: auc(s, I) for k, s in S.items()}
print("full-set AUROC:", {k: round(v, 4) for k, v in full.items()}, "n_I", len(I), "n_studies", len(us))
print(D.chosen.value_counts().to_dict()); print("B: chosen-published mean diff", (D.auc_B_chosen - D.auc_B_published).mean())
json.dump(dict(full=full, chosen_counts=D.chosen.value_counts().to_dict(), n_I=len(I), n_studies=int(len(us))), open(f"{OUT}/sign_rule_split.json", "w"), indent=1)
