"""GEDI: write results/tables/r4_gedi_selfmrna.tsv and r4_gedi_repro.tsv from r4_gedi_v1 outputs."""
import pandas as pd, numpy as np
RUN = "/data/rba2/runs/r4_gedi_v1"; T = "/home/ubuntu/rba-experiments2/results/tables"
R = pd.read_csv(f"{RUN}/own_vs_published.tsv", sep="\t")
A = pd.read_csv(f"{RUN}/alltf_reimpl_vs_own.tsv", sep="\t")
C = pd.read_csv("/home/ubuntu/rba-experiments2/results/plot_data/r4_gedi_threshold_curve.tsv", sep="\t")
r1 = pd.read_csv(f"{RUN}/r1_tfsets.tsv", sep="\t"); import os
rs = pd.concat([pd.read_csv(f, sep="\t") for f in [f"{RUN}/repro_summary_decoupler_py.tsv", f"{RUN}/repro_summary_decoupler.tsv"] if os.path.exists(f)])
CLASS = open(f"{RUN}/comparison_class.txt").read().strip()
base = dict(candidate_id="gedi", paper="Madrigal 2024 Nat Commun (GEDI)", panel_role="supp", task="cell discrimination (TF-perturbed vs other cells, held-out batch)",
            metric="per-TF cell AUROC", eval_unit="TF (evaluation batch)", resample_unit="TF")
rows = []
for _, r in R.iterrows():
    main = r.method in ("GEDI hyperellipsoid",)
    rows.append(dict(base, figure_panel=f"{r.panel} right (p<=1e-5 TFs; main-text mean 0.86)", n_units=r.n_common, method=r.method, method_value=r.method_mean,
                     own_value=r.own_mean, diff=r["diff"], ci_lo=r.ci_lo, ci_hi=r.ci_hi, n_resample_units=r.n_common if r.panel != "SuppFig11a+b" else np.nan,
                     comparison_class=CLASS, run_type="reported", repro_status="method value = author Source Data; eval cells checked via reimplemented ulm/wmean/mlm",
                     n_original=r.n_published if not pd.isna(r.n_published) else 29, n_pair_common=r.n_common, n_all_common=r.n_common,
                     notes=("PRIMARY. " if main else "") + f"method wins {int(r.method_wins)}/ own wins {int(r.own_wins)}; single source study (GSE127202), CI = TF-level variability within one study"
                           + (f"; {r.note}" if isinstance(r.get('note'), str) else "") + "; own = additional_condition (logNormCounts of TF gene, lower = perturbed)"))
for panel in ["SuppFig11a", "SuppFig11b"]:
    c = C[(C.panel == panel) & (C.pvalue == 1)].iloc[0]
    for m, col in [("GEDI hyperellipsoid", "pub_gedi_hyperellipsoid"), ("GEDI hyperplane", "pub_gedi_hyperplane")]:
        rows.append(dict(base, figure_panel=f"{panel} left, all TFs (p<=1)", metric="mean per-TF cell AUROC", n_units=int(c.n_tf_reproduced_set), method=m,
                         method_value=c[col], own_value=c.own_mean, diff=np.nan, ci_lo=np.nan, ci_hi=np.nan, n_resample_units=np.nan,
                         comparison_class="aggregate_only", run_type="reported", repro_status="author per-TF values for all TFs not published",
                         n_original=np.nan, n_pair_common=np.nan, n_all_common=np.nan,
                         notes=f"own mean over reproduced eval TF set ({int(c.n_tf_reproduced_set)} TFs); author TF count for p<=1 not stated; best published method at p<=1: {c.pub_best_method} {c.pub_best:.3f}"))
for _, a in A.iterrows():
    rows.append(dict(base, figure_panel=f"{a.panel} all TFs (additional)", n_units=a.n_tf, method=a.method, method_value=a.method_mean, own_value=a.own_mean,
                     diff=a["diff"], ci_lo=a.ci_lo, ci_hi=a.ci_hi, n_resample_units=a.n_tf, comparison_class="direct_partial_panel", run_type="independent_reimpl",
                     repro_status="see r4_gedi_repro.tsv", n_original=a.n_tf, n_pair_common=a.n_tf, n_all_common=a.n_tf,
                     notes="reimplemented decoupleR method (2.16.0) with scoreMarkers Cohen's d signatures from the other batch; not GEDI; separate estimand"))
cols = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method", "method_value", "own_value", "diff", "ci_lo", "ci_hi",
        "resample_unit", "n_resample_units", "comparison_class", "run_type", "repro_status", "n_original", "n_pair_common", "n_all_common", "notes"]
pd.DataFrame(rows)[cols].to_csv(f"{T}/r4_gedi_selfmrna.tsv", sep="\t", index=False)
rep = []
for _, r in r1.iterrows():
    rep.append(dict(candidate_id="gedi", item=f"R1 TF set p<=1e-5 ({r.panel}), PCA variant {r.variant}", original=r.n_pub, reproduced=r.n_sel, tolerance="exact set",
                    status="match" if r.exact else "superset" if r.n_match == r.n_pub else "partial", note=f"extra={r.extra if isinstance(r.extra, str) else ''}; missing={r.missing if isinstance(r.missing, str) else ''}",
                    run_type="independent_reimpl"))
for _, r in rs.iterrows():
    rep.append(dict(candidate_id="gedi", item=f"R2 {r.method} [{r.impl}] {r.quantity} ({r.figure_panel})", original=round(r.published_mean, 4), reproduced=round(r.reproduced_mean, 4),
                    tolerance=r.tolerance, status=("reproduced" if r.max_abs_diff <= 0.02 else f"partial: {int(r.n_within_002)}/{int(r.n_reproduced)} TFs within tolerance (outlier GSC)") if not pd.isna(r.get("n_within_002")) else ("reproduced" if r.max_abs_diff <= 0.02 else "not_reproduced"),
                    note=f"max|diff|={r.max_abs_diff:.3f}" + (f"; within 0.02: {int(r.n_within_002)}/{int(r.n_reproduced)}; pearson={r.pearson:.3f}" if not pd.isna(r.get('pearson')) else ""),
                    run_type="independent_reimpl"))
pd.DataFrame(rep).to_csv(f"{T}/r4_gedi_repro.tsv", sep="\t", index=False)
print(pd.DataFrame(rows)[["figure_panel", "method", "method_value", "own_value", "diff", "ci_lo", "ci_hi", "comparison_class"]].round(3).to_string())
