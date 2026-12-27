"""01 H3/H4: intersections of evaluable perturbations across the 8 methods and claims on the common set.
Input: author output CSVs (reaggregated_author_output). Unit: perturbation = TF__dataset (true perturbed TF, same experiment)."""
import pathlib, itertools, numpy as np, pandas as pd, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "scripts"))
from rba2 import intersect
S = "/data/rba2/src/p01_zhu/result/auc/"
M8 = {"decoupleR": "Consensus_CollecTRI", "pySCENIC": "pySCENIC", "PISCES": "PISCES", "hdWGCNA": "hdWGCNA",
      "scMINER": "scMINER", "TIGER": "TIGER_DoRothEA", "metaTF": "metaTF_Merge", "scRegulate": "scRegulate_CollecTRI"}
roc = pd.read_csv(S + "auroc_cell.csv", index_col=0); prc = pd.read_csv(S + "auprc_cell.csv", index_col=0); rk = pd.read_csv(S + "au_rank.csv", index_col=0)
ds = roc.index.str.split("__").str[1]; tf = roc.index.str.split("__").str[0]
src = pd.read_csv("/data/rba2/src/p01_zhu/dataset/dataset_filtered.csv").set_index("Data Index")["GSE_ID"]
study = pd.Series(ds.map(src), index=roc.index)
sets = {m: set(roc.index[roc[c].notna()]) for m, c in M8.items()}
I = intersect.common(sets)
def describe(S_):
    S_ = list(S_); return dict(n_perturbations=len(S_), n_datasets=len(set(x.split("__")[1] for x in S_)),
                               n_studies=len(set(study[x] for x in S_)), n_unique_tf=len(set(x.split("__")[0] for x in S_)))
rows = [dict(subset="all_8", **describe(I))]
for m, n in intersect.leave_one_out(sets).items():
    rows.append(dict(subset=f"all_but_{m}", **describe(intersect.common({k: v for k, v in sets.items() if k != m}))))
for m in sets: rows.append(dict(subset=f"only_{m}", **describe(sets[m])))
pd.DataFrame(rows).to_csv(ROOT / "results/tables/p01_intersections.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
ks = {k: intersect.k_subset_sizes(sets, k) for k in range(1, 9)}
pd.DataFrame([dict(k=k, min=min(v), median=float(np.median(v)), max=max(v), n_combos=len(v)) for k, v in ks.items()]).to_csv(ROOT / "results/plot_data/p01_k_vs_common.tsv", sep="\t", index=False)
pw = pd.DataFrame(index=list(M8), columns=list(M8), dtype=float)
for a in M8:
    for b in M8: pw.loc[a, b] = len(sets[a] & sets[b])
pw.to_csv(ROOT / "results/plot_data/p01_pairwise_common.tsv", sep="\t")
# claims on own coverage vs common set
res = []
for metric, tab, agg in [("auroc_mean", roc, "mean"), ("ap_median", prc, "median"), ("nrank_mean", rk, "mean")]:
    Ic = sorted(set.intersection(*[set(tab.index[tab[c].notna()]) for c in M8.values()]))
    for m, c in M8.items():
        own = tab[c].dropna()
        res.append(dict(metric=metric, method=m, set="own_coverage", n=len(own), value=getattr(own, agg)()))
        res.append(dict(metric=metric, method=m, set="common_8", n=len(Ic), value=getattr(tab.loc[Ic, c], agg)() if Ic else np.nan))
R = pd.DataFrame(res)
R["rank"] = R.groupby(["metric", "set"])["value"].rank(ascending=lambda: None) if False else np.nan
for (mt, st), g in R.groupby(["metric", "set"]):
    asc = mt == "nrank_mean"
    R.loc[g.index, "rank"] = g["value"].rank(ascending=asc)
R.to_csv(ROOT / "results/tables/p01_common_set_claims.tsv", sep="\t", index=False)
print(R.pivot_table(index="method", columns=["metric", "set"], values=["value"]).round(3).to_string())
print(R.pivot_table(index="method", columns=["metric", "set"], values=["rank"]).to_string())
# key pairwise claims on pairwise-common set
pairs = [("metaTF", "pySCENIC"), ("metaTF", "decoupleR"), ("pySCENIC", "decoupleR"), ("decoupleR", "scMINER")]
pr = []
rng = np.random.default_rng(2026)
for a, b in pairs:
    P = sorted(sets[a] & sets[b]); d = roc.loc[P, M8[a]] - roc.loc[P, M8[b]]
    # study-level bootstrap of mean difference
    st = study[P]; us = st.unique(); boots = []
    for _ in range(2000):
        pick = rng.choice(us, len(us)); idx = np.concatenate([np.where(st.values == s)[0] for s in pick])
        boots.append(d.values[idx].mean())
    pr.append(dict(a=a, b=b, n_pairwise=len(P), n_studies=len(us), mean_diff_pairwise=d.mean(), ci_lo=np.percentile(boots, 2.5), ci_hi=np.percentile(boots, 97.5),
                   own_diff=roc[M8[a]].mean() - roc[M8[b]].mean(), common8_diff=(roc.loc[sorted(I), M8[a]] - roc.loc[sorted(I), M8[b]]).mean() if I else np.nan,
                   frac_a_better=(d > 0).mean()))
pd.DataFrame(pr).to_csv(ROOT / "results/tables/p01_pairwise_claims.tsv", sep="\t", index=False)
print(pd.DataFrame(pr).round(4).to_string(index=False))
print("all-8 common perturbations:", sorted(I))
