"""01: each method's per-perturbation cell AUROC (authors' CSV, Zhu b904196) vs TF own-mRNA (selfmrna_v2, all measurable TFs).

    /data/conda/envs/rba2-dcp/bin/python scripts/analysis/p01_selfmrna_compare.py

Method columns as in the paper's 8-method comparison (decoupleR = Consensus_CollecTRI, TIGER = TIGER_DoRothEA,
metaTF = metaTF_Merge, scRegulate = scRegulate_CollecTRI). Sets: pairwise (method and own-mRNA both scored), and the
common set (all 8 methods and own-mRNA scored). Difference = method - own-mRNA (positive = method better).
Uncertainty: GSE_ID cluster bootstrap (paired), B=2000, seed 20261228. Also AP. Perturbations scored by the authors but absent or
unmeasured in our rerun are counted. run_type: reaggregated_author_output (methods) + additional_condition (own-mRNA)."""
import pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; Z = pathlib.Path("/data/rba2/src/p01_zhu")
M = {"metaTF": "metaTF_Merge", "pySCENIC": "pySCENIC", "scMINER": "scMINER", "decoupleR": "Consensus_CollecTRI", "PISCES": "PISCES",
     "hdWGCNA": "hdWGCNA", "TIGER": "TIGER_DoRothEA", "scRegulate": "scRegulate_CollecTRI"}
A = pd.read_csv(Z / "result/auc/auroc_cell.csv", index_col=0); P = pd.read_csv(Z / "result/auc/auprc_cell.csv", index_col=0) if (Z / "result/auc/auprc_cell.csv").exists() else None
D = pd.read_csv(Z / "dataset/dataset_filtered.csv", encoding="utf-8-sig"); gse = dict(zip(D["Data Index"], D["GSE_ID"]))
own = pd.read_csv(ROOT / "results/tables/p01_selfmrna_v2.tsv", sep="\t").set_index("perturbation")
old = pd.read_csv(ROOT / "results/tables/p01_selfexpr.tsv", sep="\t").query("condition == 'tf_own_mrna'").set_index("perturbation")
X = A[list(M.values())].rename(columns={v: k for k, v in M.items()})
X["own_mRNA"] = own.p01_auroc.reindex(X.index)
X["gse"] = [gse[i.split("__", 1)[1]] for i in X.index]
cov = dict(author_perturbations=len(A), own_scored=int(X.own_mRNA.notna().sum()), own_scored_old_restricted=int(old.p01_auroc.notna().sum()),
           author_not_in_rerun=int((~X.index.isin(own.index)).sum()))
rng = np.random.default_rng(20261228); B = 2000
def boot(df, col):
    us = df.gse.unique(); G = {u: df.index[df.gse == u] for u in us}; out = []
    for _ in range(B):
        idx = np.concatenate([G[u] for u in rng.choice(us, len(us))]); s = df.loc[idx]
        out.append((s[col] - s.own_mRNA).mean())
    return np.percentile(out, [2.5, 97.5])
rows = []
common = X.dropna(subset=list(M) + ["own_mRNA"])
for m in M:
    pw = X.dropna(subset=[m, "own_mRNA"])
    lo, hi = boot(pw, m)
    rows.append(dict(set="pairwise", method=m, n=len(pw), n_datasets=pw.index.str.split("__").str[1].nunique(), n_gse=pw.gse.nunique(),
                     method_mean=pw[m].mean(), own_mean=pw.own_mRNA.mean(), diff=(pw[m] - pw.own_mRNA).mean(), ci_lo=lo, ci_hi=hi,
                     frac_method_gt_own=float((pw[m] > pw.own_mRNA).mean())))
    lo, hi = boot(common, m)
    rows.append(dict(set="common_8_methods_plus_own", method=m, n=len(common), n_datasets=common.index.str.split("__").str[1].nunique(), n_gse=common.gse.nunique(),
                     method_mean=common[m].mean(), own_mean=common.own_mRNA.mean(), diff=(common[m] - common.own_mRNA).mean(), ci_lo=lo, ci_hi=hi,
                     frac_method_gt_own=float((common[m] > common.own_mRNA).mean())))
T = pd.DataFrame(rows)
# ranks on the common set, with and without own-mRNA
r = common[list(M) + ["own_mRNA"]].mean().sort_values(ascending=False)
T["common_rank_with_own"] = T.method.map({k: i + 1 for i, k in enumerate(r.index)})
r8 = common[list(M)].mean().sort_values(ascending=False); T["common_rank_without_own"] = T.method.map({k: i + 1 for i, k in enumerate(r8.index)})
T.insert(0, "run_type", "reaggregated_author_output+additional_condition")
for k, v in cov.items(): T[k] = v
T["own_rank_common"] = int(list(r.index).index("own_mRNA") + 1)
T.to_csv(ROOT / "results/tables/p01_selfmrna_compare.tsv", sep="\t", index=False, float_format="%.4f")
X.to_csv(ROOT / "results/plot_data/p01_selfmrna_points.tsv", sep="\t", float_format="%.5f")
print(T.round(3).to_string(index=False)); print(cov); print(r.round(3))
