"""01 (exploratory, added after viewing results; see docs/amendments.md): metaTF_Merge vs metaTF_Prior on perturbations where both
were scored (author result/auc/auroc_cell.csv, Zhu repo b904196). Per-perturbation difference Merge - Prior; source-study cluster
bootstrap: GSE_ID groups (dataset/dataset_filtered.csv) resampled with replacement in their order of first appearance, all
perturbations of a drawn group kept, mean of per-perturbation differences. B=10000, numpy default_rng(20261228).
Note: Merge also changes network structure (prior + PIDC edges), so this is not a pure route-C contrast.
Output: results/tables/p01_prior_vs_merge.tsv. run_type = reaggregated_author_output + additional_condition (bootstrap)."""
import pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; Z = pathlib.Path("/data/rba2/src/p01_zhu")
A = pd.read_csv(Z / "result/auc/auroc_cell.csv", index_col=0)
D = pd.read_csv(Z / "dataset/dataset_filtered.csv", encoding="utf-8-sig")
g = dict(zip(D["Data Index"], D["GSE_ID"]))
P = A[["metaTF_Prior", "metaTF_Merge"]].dropna()
P = P.assign(dataset=[i.split("__", 1)[1] for i in P.index]); P["gse"] = P.dataset.map(g); P["d"] = P.metaTF_Merge - P.metaTF_Prior
assert P.gse.notna().all(), P[P.gse.isna()]
order = list(dict.fromkeys(P.gse)); grp = {u: P.d[P.gse == u].values for u in order}
rng = np.random.default_rng(20261228); bs = np.empty(10000)
for b in range(10000):
    bs[b] = np.concatenate([grp[u] for u in rng.choice(order, len(order), replace=True)]).mean()
R = pd.DataFrame([dict(n_pairs=len(P), n_merge_higher=int((P.d > 0).sum()), n_prior_higher=int((P.d < 0).sum()), n_tie=int((P.d == 0).sum()),
    mean_prior=P.metaTF_Prior.mean(), mean_merge=P.metaTF_Merge.mean(), mean_diff=P.d.mean(), n_source_groups=len(order),
    ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), B=10000, seed=20261228, unit="perturbation; resampling unit GSE_ID",
    run_type="reaggregated_author_output", source="Zhu repo b904196 result/auc/auroc_cell.csv")])
R.to_csv(ROOT / "results/tables/p01_prior_vs_merge.tsv", sep="\t", index=False)
P[["dataset", "gse", "metaTF_Prior", "metaTF_Merge", "d"]].to_csv(ROOT / "results/plot_data/p01_prior_vs_merge_pairs.tsv", sep="\t")
print(R.T.to_string()); print(P.groupby("gse").d.agg(["size", "mean"]).round(3).to_string())
