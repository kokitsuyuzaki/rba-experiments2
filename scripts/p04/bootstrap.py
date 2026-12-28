"""04: method - own-mRNA AUROC differences over TFs (TF-level bootstrap, B=2000, seed 20261228).
Input results/tables/p04_per_tf_auroc.tsv (own_mrna_dorothea.R). Output results/tables/p04_own_mrna_vs_methods.tsv
and p04_dorothea_repro.tsv. comparability:
  'comparable'  = both AUROCs computed here on the same reconstructed cells with the same evaluator
  'partial'     = method value is the Table S2 reported value (authors' cell set, reported 4325 cells, not reproduced),
                  own-mRNA computed on the reconstructed cell set -> cell sets differ."""
import numpy as np, pandas as pd
T = "/home/ubuntu/rba-experiments2/results/tables"
d = pd.read_csv(f"{T}/p04_per_tf_auroc.tsv", sep="\t")
B, SEED = 2000, 20261228
arms = {"metaTF_reported": ("reported_metaTF", "partial"), "SCENIC_reported": ("reported_SCENIC", "partial"),
        "DoRothEA_reported": ("reported_DoRothEA", "partial"),
        "DoRothEA_reproduced": ("auroc_DoRothEA_dorothea_1.22.0", "comparable"),
        "DoRothEA_reproduced_shippedregulons": ("auroc_DoRothEA_scATFR_shipped", "comparable")}
rows = []
for cs, g in d.groupby("cell_set"):
    rng = np.random.default_rng(SEED)
    for arm, (col, comp) in arms.items():
        s = g[g.auroc_own_mRNA.notna() & g[col].notna()]
        m, o = s[col].to_numpy(), s.auroc_own_mRNA.to_numpy(); n = len(s)
        diff = m - o
        idx = rng.integers(0, n, size=(B, n))
        bd = diff[idx].mean(1); bm = m[idx].mean(1); bo = o[idx].mean(1)
        rows.append(dict(cell_set=cs, method=arm, comparability=comp, n_tfs=n, tfs=",".join(s.tf),
                         mean_method=m.mean(), mean_own_mRNA=o.mean(), mean_diff=diff.mean(),
                         diff_lo=np.percentile(bd, 2.5), diff_hi=np.percentile(bd, 97.5),
                         median_diff=np.median(diff), n_method_gt_own=int((diff > 0).sum()), n_method_lt_own=int((diff < 0).sum()),
                         mean_method_lo=np.percentile(bm, 2.5), mean_method_hi=np.percentile(bm, 97.5),
                         mean_own_lo=np.percentile(bo, 2.5), mean_own_hi=np.percentile(bo, 97.5),
                         B=B, seed=SEED))
R = pd.DataFrame(rows); R.to_csv(f"{T}/p04_own_mrna_vs_methods.tsv", sep="\t", index=False)
print(R[["cell_set", "method", "comparability", "n_tfs", "mean_method", "mean_own_mRNA", "mean_diff", "diff_lo", "diff_hi", "n_method_gt_own"]].round(3).to_string())
# reproduction fidelity of DoRothEA vs Table S2
rr = []
for cs, g in d.groupby("cell_set"):
    for col in ["auroc_DoRothEA_dorothea_1.22.0", "auroc_DoRothEA_scATFR_shipped"]:
        s = g[g[col].notna() & g.reported_DoRothEA.notna()]
        e = s[col] - s.reported_DoRothEA
        rr.append(dict(cell_set=cs, regulons=col.replace("auroc_DoRothEA_", ""), n_tfs=len(s), pearson=s[col].corr(s.reported_DoRothEA),
                       spearman=s[col].corr(s.reported_DoRothEA, method="spearman"), mean_abs_diff=e.abs().mean(), max_abs_diff=e.abs().max(),
                       n_within_0p01=int((e.abs() <= 0.01).sum()), n_within_0p05=int((e.abs() <= 0.05).sum()),
                       mean_reproduced=s[col].mean(), mean_reported=s.reported_DoRothEA.mean()))
pd.DataFrame(rr).to_csv(f"{T}/p04_dorothea_repro.tsv", sep="\t", index=False)
print(pd.DataFrame(rr).round(3).to_string())
