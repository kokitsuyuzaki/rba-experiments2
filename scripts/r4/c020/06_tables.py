"""C020: write results/tables/r4_c020_selfmrna.tsv and r4_c020_repro.tsv from run outputs (r4_c020_v1)."""
import pandas as pd, numpy as np
RUN = "/data/rba2/runs/r4_c020_v1"; T = "/home/ubuntu/rba-experiments2/results/tables"
S = pd.read_csv(f"{RUN}/own_summary.tsv", sep="\t", header=None, index_col=0)[1]
tu = pd.read_csv(f"{RUN}/bitfam_tf_used.tsv", sep="\t")
f = lambda k: float(S[k])
base = dict(candidate_id="c020", paper="Gao 2021 Genome Res (BITFAM)", task="cell discrimination (CRISPRi perturbed vs not-perturbed cells)",
            resample_unit="TF", n_resample_units=np.nan, ci_lo=np.nan, ci_hi=np.nan, diff=np.nan)
own_pool = f("pooled_own_all_negothers")
rows = []
for panel, method, val, note in [
    ("Fig6B", "BITFAM [-2000,+200]", 0.575, "main-text value"),
    ("Fig6B", "BITFAM [-1000,+100]", 0.581, "main-text value"),
    ("Fig6B", "SCENIC motif [-10kb,+10kb]", 0.537, "main-text value"),
    ("Fig6B", "SCENIC motif+ChIP [-10kb,+10kb]", 0.557, "main-text value"),
    ("S18", "BITFAM [-2000,+200], cells with guide RNA > 1", 0.603, "read from figure (approx.); guide threshold definition inconsistent between legend and text"),
    ("S18", "SCENIC motif+ChIP, cells with guide RNA > 1", 0.578, "read from figure (approx.)")]:
    rows.append(dict(base, figure_panel=panel, panel_role="main" if panel == "Fig6B" else "supp", metric="pooled AUROC over (cell, TF) pairs",
                     eval_unit="cell-TF pair (pooled)", n_units=np.nan, method=method, method_value=val, own_value=own_pool,
                     comparison_class="aggregate_only", run_type="reported", repro_status="not_attempted_compute",
                     n_original=50, n_pair_common=np.nan, n_all_common=np.nan,
                     notes=f"{note}. Own = additional_condition on Holland/03 Zenodo matrix (5,281 cells, 49/50 TFs measured; NR5A2 unmeasured), "
                           "pooled score = own log-norm expr minus mean in cells without the TF's guide; author cell set 5,174 cells and TF set unknown -> no paired difference/CI. "
                           f"Own pooled on the 21 TFs that BITFAM would use under our preprocessing = {f('pooled_own_bitfamelig_negothers'):.3f}; negatives=Scramble {f('pooled_own_all_negscramble'):.3f}."))
rows.append(dict(base, figure_panel="Fig6B (pre-specified P1)", panel_role="main", metric="per-TF cell AUROC", eval_unit="TF", n_units=int(S["n_measured"]),
                 method="BITFAM (rerun)", method_value=np.nan, own_value=f("mean_per_tf_own_negothers"), comparison_class="not_recoverable",
                 run_type="patched_official_rerun", repro_status="aborted_compute",
                 n_original=50, n_pair_common=np.nan, n_all_common=np.nan,
                 notes="BITFAM vb gradient 42 s/eval on this machine (est. >12 h, up to ~94 h); aborted per pre-spec 8 h rule. own_value = mean per-TF own AUROC "
                       f"(negatives = all other cells), 49 TFs; on the 21 BITFAM-eligible TFs {f('mean_per_tf_own_bitfamelig'):.3f}."))
rows.append(dict(base, figure_panel="S19", panel_role="supp", metric="PRAUC (8 TFs common to all methods)", eval_unit="cell-TF pair (pooled)", n_units=8,
                 method="BITFAM / SCENIC", method_value=np.nan, own_value=np.nan, comparison_class="not_recoverable", run_type="reported",
                 repro_status="not_attempted", n_original=8, n_pair_common=np.nan, n_all_common=np.nan,
                 notes="the 8 TFs are not named in the paper; values only in a bar chart (BITFAM [-2000,+200] ~0.26, SCENIC ChIP ~0.17)"))
cols = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method", "method_value", "own_value", "diff", "ci_lo", "ci_hi",
        "resample_unit", "n_resample_units", "comparison_class", "run_type", "repro_status", "n_original", "n_pair_common", "n_all_common", "notes"]
pd.DataFrame(rows)[cols].to_csv(f"{T}/r4_c020_selfmrna.tsv", sep="\t", index=False)
rep = [
    dict(item="CRISPRi cells (Supp Fig S1)", original=5174, reproduced=5281, tolerance="exact", status="not_reproduced", note="Holland/03 Zenodo matrix; BITFAM_preprocess min.cells 3/min.features 200 removes 0 cells"),
    dict(item="perturbation experiments (Methods)", original=141, reproduced=141, tolerance="exact", status="match", note="141 TF guides in the 03 matrix (+10 Scramble guides)"),
    dict(item="targeted TFs (Methods)", original=50, reproduced=50, tolerance="exact", status="match", note=""),
    dict(item="most variable genes (Supp Fig S1)", original=4844, reproduced=5000, tolerance="exact", status="not_reproduced", note="Seurat 4.3.0.1 FindVariableFeatures(nfeatures=5000) as in BITFAM_preprocess"),
    dict(item="TFs inferred (Supp Fig S1)", original=103, reproduced=int(tu.used.sum()), tolerance="exact", status="not_reproduced", note="TF_used rule of BITFAM() with bundled GTRD lists; perturbed TFs among them = 21"),
    dict(item="BITFAM [-2000,+200] pooled AUROC (Fig 6B)", original=0.575, reproduced=np.nan, tolerance="|diff|<=0.02", status="not_attempted_compute", note="rerun aborted (bitfam_ABORTED.txt)"),
    dict(item="BITFAM [-1000,+100] pooled AUROC (Fig 6B)", original=0.581, reproduced=np.nan, tolerance="|diff|<=0.02", status="not_recoverable", note="target lists for this region not distributed"),
    dict(item="SCENIC pooled AUROC (Fig 6B)", original="0.537 / 0.557", reproduced=np.nan, tolerance="|diff|<=0.02", status="not_attempted_compute", note="SCENIC not rerun (11.8 h in the paper)"),
]
pd.DataFrame(rep).assign(candidate_id="c020", run_type="patched_official_rerun").to_csv(f"{T}/r4_c020_repro.tsv", sep="\t", index=False)
print(pd.DataFrame(rows)[["figure_panel", "method", "method_value", "own_value", "comparison_class"]].to_string())
