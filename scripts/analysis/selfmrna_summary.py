"""Cross-paper table of the TF own-mRNA baseline added to each original comparison (one row per paper x panel x method).

    /data/conda/envs/rba2-dcp/bin/python scripts/analysis/selfmrna_summary.py

Reads the per-paper tables; never recomputes. diff = original method - own-mRNA (positive = the method is better), on the
same evaluation units. ci_* from the per-paper paired cluster bootstrap (unit in ci_unit). Output results/tables/selfmrna_summary.tsv."""
import pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; T = ROOT / "results/tables"; RUN = pathlib.Path("/data/rba2/runs")
rows = []
def add(**k): rows.append(k)
# 01 Zhu: cell discrimination, mean cell AUROC; promoted/best method metaTF (Merge); pairwise set
c = pd.read_csv(T / "p01_selfmrna_compare.tsv", sep="\t")
for r in c.itertuples():
    add(paper_id="01", panel="cell AUROC, " + ("pairwise set" if r.set == "pairwise" else "8-method common set"), task="cell discrimination", metric="mean cell AUROC",
        method=r.method, primary=(r.method == "metaTF"), method_value=r.method_mean, own_value=r.own_mean, diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi,
        ci_unit="GSE series (11)", n_units=r.n, unit="perturbation", n_tfs=np.nan, n_sources_or_studies=r.n_gse,
        rank_without_own=r.common_rank_without_own if r.set != "pairwise" else np.nan, rank_with_own=r.common_rank_with_own if r.set != "pairwise" else np.nan,
        own_selection="perturbations kept only if the TF's own mean expression moved in the expected direction (except one CRISPR-KO dataset)", previously_compared="no")
# 02 CollecTRI: TF identification on KnockTF, official mc metrics (consensus), intervals from fast bootstrap
s = pd.read_csv(RUN / "r02_selfmrna_v1/selfmrna_summary.tsv", sep="\t")
b = pd.read_csv(T / "p02_selfmrna_boot.tsv", sep="\t") if (T / "p02_selfmrna_boot.tsv").exists() else None
for r in s.itertuples():
    if r.condition == "excluded_only": continue
    for met, col, bm in [("mcAUROC", "mcauroc", "pooled_auroc"), ("mcAUPRC (pi0=0.5)", "mcauprc", "pooled_auprc_pi0.5")]:
        lo = hi = np.nan
        if b is not None:
            q = b[(b.net == r.net) & (b.condition == r.condition) & (b.method == "consensus") & (b.metric == bm)]
            if len(q): lo, hi = q.ci_lo.item(), q.ci_hi.item()
        add(paper_id="02", panel=f"KnockTF, {r.net}, {r.condition}", task="TF identification", metric=met, method=f"{r.net} (consensus)",
            primary=(r.net == "CollecTRI" and r.condition == "authors_selection"), method_value=getattr(r, f"consensus_{col}"), own_value=getattr(r, f"ownmrna_{col}"),
            diff=getattr(r, f"consensus_{col}") - getattr(r, f"ownmrna_{col}"), ci_lo=lo, ci_hi=hi, ci_unit="study (PubMed ID); pooled metric per replicate",
            n_units=r.n_experiments, unit="experiment", n_tfs=r.n_tfs, n_sources_or_studies=r.n_studies, rank_without_own=np.nan, rank_with_own=np.nan,
            own_selection="experiments kept only if the TF's own logFC < -1" if r.condition == "authors_selection" else "selection removed (sensitivity)", previously_compared="no")
# 03 Holland: pooled AUROC per dataset (all-methods set)
h = pd.read_csv(T / "p03_selfmrna.tsv", sep="\t")
for r in h[(h.subset == "all_methods") & (h.arm != "own_mRNA")].itertuples():
    add(paper_id="03", panel=f"Fig. 3a, {r.analysis}", task="TF identification (pooled over contrasts)", metric="pooled AUROC", method=r.arm,
        primary=(r.arm == "DoRothEA"), method_value=r.auroc, own_value=r.own_mRNA_auroc, diff=r.diff_vs_own, ci_lo=r.ci_lo, ci_hi=r.ci_hi,
        ci_unit="perturbed TF cluster", n_units=r.n_pos, unit="positive contrast", n_tfs=r.n_tf_pos, n_sources_or_studies=np.nan,
        rank_without_own=r.rank_without_own, rank_with_own=r.rank_with_own,
        own_selection="CRISPRi: contrasts kept only if the target's logFC < 0 (QC)" if "crispri" in r.analysis and "noqc" not in r.analysis.lower() else "none on own mRNA",
        previously_compared="no")
# 05 TFActProfiler: KD pseudobulk, ulm, authors' selection (fold_expr < 1)
f = pd.read_csv(T / "p05_selfmrna.tsv", sep="\t")
for r in f[f.condition.isin(["authors_selection", "selection_removed"]) & f.ulm_auroc.notna()].itertuples():
    for met, mv, ov, d, lo, hi in [("pooled AUROC", r.ulm_auroc, r.own_auroc, r.diff_auroc, r.diff_auroc_ci_lo, r.diff_auroc_ci_hi),
                                   ("calibrated AUPRC (pi0=0.5)", r.ulm_auprc, r.own_auprc, r.diff_auprc, r.diff_auprc_ci_lo, r.diff_auprc_ci_hi)]:
        add(paper_id="05", panel=f"KD benchmark, {r.cell_line}, {r.condition}", task="TF identification", metric=met, method=f"{r.net} + ulm",
            primary=(r.net == "TFActProfiler" and r.condition == "authors_selection"), method_value=mv, own_value=ov, diff=d, ci_lo=lo, ci_hi=hi,
            ci_unit="perturbed TF cluster", n_units=r.n_experiments, unit="pseudobulk KD", n_tfs=r.n_tfs, n_sources_or_studies=np.nan,
            rank_without_own=np.nan, rank_with_own=np.nan,
            own_selection="KDs kept only if the target's own expression fell (fold_expr < 1)" if r.condition == "authors_selection" else "selection removed (sensitivity)",
            previously_compared="no")
# 07 DoRothEA: B1, as-coded AUPRC (primary) and AUROC; levels on their own rows
g = pd.read_csv(T / "p07_selfmrna.tsv", sep="\t")
for lev in "ABCDE":
    q = g[(g.subset == f"level_{lev}") & (g.row_set == "common") & (g.method == f"DoRothEA_{lev}")]
    for r in q.itertuples():
        add(paper_id="07", panel=f"B1, level {lev}", task="TF identification", metric=f"{r.metric} ({r.direction})", method=f"DoRothEA {lev}",
            primary=(lev == "A" and r.metric == "AUPRC" and r.direction == "as_coded"), method_value=r.estimate, own_value=r.own_estimate, diff=r.diff_vs_own,
            ci_lo=r.ci_lo, ci_hi=r.ci_hi, ci_unit="GEO study", n_units=r.n_experiments, unit="experiment", n_tfs=r.n_perturbed_TFs, n_sources_or_studies=r.n_studies,
            rank_without_own=np.nan, rank_with_own=np.nan, own_selection="124/130 experiments kept only if the TF changed significantly in the expected direction",
            previously_compared="no")
# 08 decoupleR: RNA benchmark, AUROC (and AP) per statistic
e = pd.read_csv(T / "p08_selfmrna.tsv", sep="\t")
for r in e[e.diff_vs_own_auroc.notna()].itertuples():
    add(paper_id="08", panel="RNA benchmark (92 experiments)", task="TF identification", metric="AUROC (100 down-samplings)", method=r.statistic,
        primary=(r.statistic == "consensus"), method_value=r.auroc, own_value=e.loc[e.statistic == "ownmrna", "auroc"].item(), diff=r.diff_vs_own_auroc,
        ci_lo=r.diff_ci_lo, ci_hi=r.diff_ci_hi, ci_unit="GSE series", n_units=r.n_experiments, unit="experiment", n_tfs=40, n_sources_or_studies=r.n_gse,
        rank_without_own=r.rank_auroc - 1, rank_with_own=r.rank_auroc, own_selection="none documented; 77/92 own changes in the expected direction",
        previously_compared="no")
# 04 / 06 (if present)
for pid in ["04", "06"]:
    p = T / f"p{pid}_selfmrna_summary_rows.tsv"
    if p.exists(): rows += pd.read_csv(p, sep="\t").to_dict("records")
S = pd.DataFrame(rows); S.insert(0, "run_type", "additional_condition")
S.to_csv(T / "selfmrna_summary.tsv", sep="\t", index=False, float_format="%.4f")
print(S[S.primary].drop(columns=["own_selection"]).round(3).to_string(index=False))
