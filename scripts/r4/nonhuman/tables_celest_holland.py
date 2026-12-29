"""Write results tables for nonhuman_celest and nonhuman_hollandmouse.

CelEsT: direct comparison not_recoverable (DE matrix unpublished; raw-read reprocessing not run); additional_condition
rows from /data/rba2/runs/r4_nonhuman_v1/celest (GEO-supplied counts, DESeq2 without RAPToR) - not in the denominator.
Holland: not_recoverable; reported values from the authors' figure rds (fig/dorothea_benchmark).
"""
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
T, PD = REPO / "results/tables", REPO / "results/plot_data"
D = Path("/data/rba2/runs/r4_nonhuman_v1/celest")
RAW = Path("/data/rba2/raw/r4/nonhuman")
P_CE = "Perez 2024 Genetics CelEsT (C. elegans)"
P_HO = "Holland, Szalai & Saez-Rodriguez 2020 BBA-GRM (mouse)"
COLS = ["candidate_id", "paper", "figure_panel", "panel_role", "task", "metric", "eval_unit", "n_units", "method",
        "method_value", "own_value", "diff", "ci_lo", "ci_hi", "resample_unit", "n_resample_units", "comparison_class",
        "run_type", "repro_status", "n_original", "n_pair_common", "n_all_common", "notes"]

# ---------------- CelEsT ----------------
rows = [dict(candidate_id="nonhuman_celest", paper=P_CE, figure_panel="Fig1f", panel_role="main",
             task="TF identification (pooled experiment x TF)", metric="pooled_AUROC", eval_unit="experiment x TF",
             n_units=87, method="CelEsT mlm", method_value=0.638, own_value=np.nan, diff=np.nan, ci_lo=np.nan,
             ci_hi=np.nan, resample_unit="GSE", n_resample_units=np.nan, comparison_class="not_recoverable",
             run_type="reported", repro_status="not reproduced (benchmark DE matrix unpublished)", n_original=87,
             n_pair_common=np.nan, n_all_common=np.nan,
             notes="benchmark_DEstats_RAPToR.txt not released; reprocessing 581 SRA runs (~0.9 TB fastq, est. "
                   "100-150 CPU-h alignment + RAPToR) not run per brief"),
        dict(candidate_id="nonhuman_celest", paper=P_CE, figure_panel="Fig1f", panel_role="main",
             task="TF identification (pooled experiment x TF)", metric="pooled_AUPRC_calibrated",
             eval_unit="experiment x TF", n_units=87, method="CelEsT mlm", method_value=0.719, own_value=np.nan,
             diff=np.nan, ci_lo=np.nan, ci_hi=np.nan, resample_unit="GSE", n_resample_units=np.nan,
             comparison_class="not_recoverable", run_type="reported",
             repro_status="not reproduced (benchmark DE matrix unpublished)", n_original=87, n_pair_common=np.nan,
             n_all_common=np.nan, notes="as above")]
pm = pd.read_csv(D / "pooled_metrics.tsv", sep="\t")
rm = pd.read_csv(D / "rank_metrics.tsv", sep="\t")
meta = pd.read_csv(D / "meta.tsv", sep="\t", header=None, index_col=0)[1]
for _, r in pd.concat([pm, rm]).iterrows():
    rows.append(dict(candidate_id="nonhuman_celest", paper=P_CE, figure_panel=f"Fig1f analogue [{r.stratum}]",
                     panel_role="main" if r.stratum == "all" else "stratum",
                     task="TF identification", metric=r.metric,
                     eval_unit="experiment x TF" if r.metric.startswith("pooled") else "experiment",
                     n_units=int(r.n_experiments), method=f"CelEsT {r.method}", method_value=r.method_value,
                     own_value=r.own_value, diff=r["diff"], ci_lo=r.ci_lo, ci_hi=r.ci_hi, resample_unit="GSE",
                     n_resample_units=int(r.n_gse), comparison_class="not_recoverable",
                     run_type="additional_condition", repro_status="different input; original 0.638/0.719 not expected",
                     n_original=87, n_pair_common=int(r.n_experiments), n_all_common=int(r.n_experiments),
                     notes=("GEO-supplied counts, DESeq2 Wald stat, no RAPToR; NA->0 for method input as original; "
                            f"own NaN pairs dropped for all ({meta['n_pairs_dropped_own_nan']} of "
                            f"{meta['n_pairs_total']}); not in denominator")
                     + (f"; wins/ties/losses {int(r.wins)}/{int(r.ties)}/{int(r.losses)}"
                        if r.metric == "mean_scaled_rank" else "")))
pd.DataFrame(rows)[COLS].to_csv(T / "r4_nonhuman_celest_selfmrna.tsv", sep="\t", index=False)
mlm_all = pm[(pm.stratum == "all") & (pm.method == "mlm")].set_index("metric")
pd.DataFrame([dict(candidate_id="nonhuman_celest", figure_panel="Fig1f", method="CelEsT mlm", metric=m,
                   original_value=v, reproduced_value=mlm_all.loc[m, "method_value_allpairs"],
                   abs_diff=abs(v - mlm_all.loc[m, "method_value_allpairs"]), tolerance=np.nan, within_tolerance=False,
                   run_type="additional_condition",
                   notes=f"different input (GEO counts, {int(mlm_all.loc[m, 'n_experiments'])} of 87 experiments, "
                         "no RAPToR, different alignment); not a reproduction")
              for m, v in [("pooled_AUROC", 0.638), ("pooled_AUPRC_calibrated", 0.719)]]
             ).to_csv(T / "r4_nonhuman_celest_repro.tsv", sep="\t", index=False)
s2 = pd.read_excel(RAW / "celest_ms_github/S2.xlsx", sheet_name="Table S2 - benchmark studies")
stt = pd.read_csv(D / "experiment_status.tsv", sep="\t").set_index("experiment")
src = []
for _, r in s2.iterrows():
    src.append(dict(candidate_id="nonhuman_celest", figure_panel="Fig1f", source_study=r.Accession,
                    accession=r.Accession, samples_or_cells=f"C: {r.control_samples} | T: {r.treatment_samples}",
                    control=r.Note if isinstance(r.Note, str) else "matched control (S2)", tf=r.TF_name,
                    perturbation_type=f"{r['mode']}:{r.method}", timepoint=r.dev_stage, contrast_id=r.ExperimentNo,
                    cell_line=f"C. elegans {r.sample_type}",
                    notes=f"additional-condition status: {stt.loc[r.ExperimentNo, 'status']} "
                          f"({stt.loc[r.ExperimentNo, 'reason']})"))
pd.DataFrame(src).to_csv(T / "r4_nonhuman_celest_sources.tsv", sep="\t", index=False)
pd.read_csv(D / "per_experiment.tsv", sep="\t").to_csv(PD / "r4_nonhuman_celest_per_experiment.tsv", sep="\t",
                                                       index=False)

# ---------------- Holland (mouse) ----------------
hrows = [dict(candidate_id="nonhuman_hollandmouse", paper=P_HO, figure_panel="Fig3 (mouse DoRothEA AB vs TRRUST)",
              panel_role="main", task="TF identification (pooled experiment x TF)", metric="pooled_AUROC",
              eval_unit="experiment x TF", n_units=97, method=m, method_value=v, own_value=np.nan, diff=np.nan,
              ci_lo=np.nan, ci_hi=np.nan, resample_unit="GSE", n_resample_units=np.nan,
              comparison_class="not_recoverable", run_type="reported",
              repro_status="values read from authors' figure rds; benchmark expression data not public",
              n_original=97, n_pair_common=np.nan, n_all_common=np.nan,
              notes="TP 97 / TN 3589, 38 TFs (global_roc_curve.rds); rebuild needs raw arrays for up to 283 GSE via "
                    "ArrayExpress + ebits microarray module (not in repo); full text not obtained")
         for m, v in [("DoRothEA AB (VIPER)", 0.7107), ("TRRUST (VIPER)", 0.6711)]]
pd.DataFrame(hrows)[COLS].to_csv(T / "r4_nonhuman_hollandmouse_selfmrna.tsv", sep="\t", index=False)
pd.DataFrame([dict(candidate_id="nonhuman_hollandmouse", figure_panel="Fig3", method="DoRothEA AB", metric="pooled_AUROC",
                   original_value=0.711, reproduced_value=0.7107, abs_diff=0.0003, tolerance=0.001,
                   within_tolerance=True, run_type="reaggregated_author_output",
                   notes="author figure object (auroc_vs_conf.rds), not a recomputation")]
             ).to_csv(T / "r4_nonhuman_hollandmouse_repro.tsv", sep="\t", index=False)
cr = pd.read_csv(RAW / "holland_github/data/creeds/single_gene_perturbations-v1.0.csv")
tfs = set(open(RAW / "holland_github/data/creeds/tf_census.txt").read().split())
mm = cr[(cr.organism == "mouse") & cr.hs_gene_symbol.isin(tfs)]
pd.DataFrame([dict(candidate_id="nonhuman_hollandmouse", figure_panel="Fig3 (candidate pool)", source_study=r.geo_id,
                   accession=r.geo_id, samples_or_cells=f"C: {r.ctrl_ids} | T: {r.pert_ids}", control="CREEDS ctrl_ids",
                   tf=r.mm_gene_symbol, perturbation_type=r.pert_type, timepoint=np.nan, contrast_id=r.id,
                   cell_line=r.cell_type, notes="CREEDS v1.0 mouse TF signature; which 97 entered Fig3 is unknown")
              for _, r in mm.iterrows()]).to_csv(T / "r4_nonhuman_hollandmouse_sources.tsv", sep="\t", index=False)
print("written")
