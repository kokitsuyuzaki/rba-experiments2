# Results tables — data dictionary

All tables are tab-separated unless the extension says otherwise. Every row that comes from a computation carries `run_type` and `run_id`
(run directories live under `$RBA2_DATA_ROOT/runs/<run_id>`, default `/data/rba2/runs`). No per-cell data are stored here.

`run_type` values: `reported` (value printed in the original paper), `author_output_csv` / `reaggregated_author_output` (re-aggregation of
files distributed by the authors), `official_rerun` (official code, unmodified apart from environment fixes), `patched_official_rerun`
(official code with a minimal patch in `patches/<ID>/`), `independent_reimpl` (our re-implementation), `additional_condition`
(a condition not in the original paper: intervention, baseline, common set, bootstrap).

## Cross-paper tables

| File | Built by | Content |
|---|---|---|
| `reproduction.tsv` | `scripts/build_reproduction.py` | One row per reproduced value: `paper_id, panel, method, metric, reported, ours, abs_diff, tolerance, status (match / within_2x_tol / mismatch), value_source (text / figure_read / author_output_*), run_type, run_id, note`. Tolerances follow plan v1.0 §6. |
| `exposure.tsv` | `scripts/build_exposure.py` from `docs/exposure_registry.tsv` | Route exposure per paper × method × route (A/B/C): `N, confirmed, unknown, refuted, structural_zero, lower=c/N, upper=(c+u)/N, tracked=(N−u)/N, evidence, source`. Unknown is never counted as zero. |
| `paired.tsv` | `scripts/build_paired.py` | Paired intervention effects on fixed evaluation units: `P_O` (original), `P_int` (intervention), `delta = P_O − P_int`, CI (`ci_unit` states the resampling unit), random-removal null range where available. |
| `claims.tsv` | manual, from `docs/audits/` | Original claims (H4): reproduced?, condition changed, result after, status (maintained / changed / not statistically supported / NA). |
| `performance.tsv` | `scripts/build_tables.py` | Early per-run performance rows (01 Dox, 02 KnockTF). Superseded for figures by `reproduction.tsv`. |

## Per-paper tables

| File | Content |
|---|---|
| `p01_reaggregate.tsv` | 01: author per-perturbation CSVs re-aggregated vs values in the text (53 rows). |
| `p01_ulm_repro.tsv` | 01: ULM (CollecTRI) rerun after the patched filter vs author CSV, per perturbation × metric (`p01_auroc, p01_ap, p01_nrank, p01_ep`). |
| `p01_selfexpr.tsv` | 01: per perturbation, three arms: `tf_own_mrna`, `ulm_collectri`, `ulm_collectri_no_self`, evaluated with the 01 evaluator re-implementation (`scripts/rba2/p01_eval.py`). |
| `p01_own_mrna_baseline.tsv` | 01: each method (author CSV) minus own-mRNA baseline AUROC, study-bootstrap CI. |
| `p01_intersections.tsv`, `p01_common_set_claims.tsv`, `p01_pairwise_claims.tsv` | 01: scorable sets by method subset; rankings on own vs common set; pairwise differences with study-bootstrap CIs. |
| `p01_knocktf_presence.tsv` | 01: KnockTF 2.0 presence of same TF / same cell line / same accession per perturbation. |
| `p01_collectri_pmid_overlap.tsv` | 01: evaluation-study PMIDs vs CollecTRI edge references. |
| `p02_official_v120_median*.csv` | 02: official decoupler 1.2.0 benchmark medians (CollecTRI, DoRothEA ABC/ABCD, ChEA3 libraries). |
| `p02_common_set.json` | 02: CollecTRI vs DoRothEA ABC on the common experiment/source set. |
| `p03_fig3a_reaggregate.tsv`, `p03_fig3a_vs_reported.tsv`, `p03_fig3a_bootstrap.tsv` | 03: Fig 3a AUROC recomputed from distributed contrast scores; TF-cluster bootstrap of pairwise differences. |
| `p03_selfmrna.tsv` | 03 (`scripts/p03/selfmrna.R`, run `r03_selfmrna_v1`, `additional_condition`): TF own-mRNA baseline under Fig. 3a conditions. Own-mRNA score = −logFC of the candidate TF's own gene in the same contrast (authors' `limma_result.rds`: the same `lmFit`+`contrasts.fit` estimate that methods receive on activity matrices, same sign flip). Columns: `analysis` (`perturbseq_7`, `perturbseq_13`, `crispri` = Fig. 3a; `crispri_noQC` = CRISPRi without the target-logFC QC exclusion, secondary), `class`, `subset` (`own_coverage` = rows with an own-mRNA score; `pair_<method>` = rows scored by both; `all_methods` = rows scored by all 5 arms), `arm` (method or `own_mRNA`), `reported` (value in the text; NA if only in the figure), `reproduced_fig3a` (our AUROC on the full Fig. 3a rows), `auroc` (on this subset), `own_mRNA_auroc`, `diff_vs_own` = arm − own_mRNA, `ci_lo`/`ci_hi` (2.5/97.5% of paired TF-cluster bootstrap, clusters = perturbed target TF, B=2000, seed 20261228), `p_boot_gt_own` (share of draws with diff > 0), `n_boot_valid`, `n_pos`, `n_neg`, `n_tf_pos` (distinct positive TFs), `n_target_clusters`, `own_rows_scored`/`rows_total` (own-mRNA coverage of the evaluation rows), `rank_without_own`/`rank_with_own` (1 = best AUROC on this subset, ties = min), `run_type`, `run_id`. Coverage by status (measured / measured_zero / constant / unmeasured / ambiguous) in `runs/r03_selfmrna_v1/coverage.tsv`. |
| `p04_tableS1_repro.tsv` | 04 (`scripts/p04/build_cellset.py`, run `r04_cellset_v1`, `independent_reimpl`): Table S1 (guide selection) recomputed from GEO GSE127202 (GSM3630200/201 cellranger filtered matrices). One row per guide (`sample`, `tf`). Guide call = exactly one guide feature with UMI > 0 in the expression matrix; `n_cells` = such cells; `n_ge10` ≥ 10 cells. `mean_pos`/`mean_ctrl` = mean raw UMI of the target TF in the guide's cells / in all Scramble cells of ≥10-cell Scramble guides (594 cells); `logFC` = ln(mean_pos + 0.001) − ln(mean_ctrl + 0.001) (the form that reproduces Table S1; natural log); `logFC_log2_rmd` = log2(mean_pos) − log2(mean_ctrl) as written in the authors' Rmd; `pval` = Welch t-test; `type_repro` = `diff` if pval < 0.05 and logFC < −1; `type_repro_log2_rmd` same with the Rmd log2 formula. `*_rep` = Table S1 values (s008); `*_match` = agreement (abs. tol. 5e-6 for means, 5e-5 for logFC); `pval_rel_diff` relative difference; `in_tableS1`, `in_tableS2` (TF among the 40 Table S2 TFs), `tf_in_matrix`. |
| `p04_cellset_summary.tsv` | same | Denominators of candidate cell sets: `n_cells, n_ctrl_cells, n_pert_cells, n_guides, n_ctrl_guides, n_tfs`, overlap with 03's Zenodo extract of the same experiment (`n_in_p03`, `p03_same_guide` = same guide call). Sets: `geo_all`, `single_guide`, `primary_alldiff` (Rmd `col_data_filter`), `primary` (Table S1 `diff` guides of the 40 Table S2 TFs + Scramble), `secondary` (all ≥10-cell guides of the 40 TFs, i.e. no own-mRNA guide selection, + Scramble), `p03_extract`, `paper_reported` (4325 cells / 106 samples / 40 TFs, not reproduced). |
| `p04_per_tf_auroc.tsv` | `scripts/p04/own_mrna_dorothea.R` (run `r04_ownmrna_v1`) | One row per `cell_set` (primary / secondary) × Table S2 TF. Evaluator as the authors' Rmd: cells = Scramble + the TF's guide cells; label Scramble = 1, KO = −1; `ROCR` AUC (AUROC = P(score_ctrl > score_KO), ties averaged). `n_ko_cells, n_ctrl_cells, n_ko_guides`; `own_status` (`measured` = gene row present; zeros are measured zeros; `unmeasured` = absent → NA); `own_frac_zero_ko/ctrl` = share of cells with zero own-gene counts; `auroc_own_mRNA` (`additional_condition`: score = scater `logNormCounts` log-expression of the TF's own gene; label-free); `auroc_DoRothEA_<regulons>` (`independent_reimpl`: viper method="scale", minsize 4, eset.filter FALSE on the same logcounts; regulons `dorothea_1.22.0` = dorothea::dorothea_hs from dorothea 1.22.0, `scATFR_shipped` = scATFR data/dorothea_regulons.rda) and `doro_targets_<regulons>`; `reported_metaTF/SCENIC/DoRothEA` = Table S2 (s007; NA as published). NA AUROC = no KO cells in this cell set. |
| `p04_own_mrna_vs_methods.tsv` | `scripts/p04/bootstrap.py` | Per `cell_set` × `method`: mean AUROC over TFs scored by both the method and own-mRNA (`n_tfs`, `tfs`), `mean_diff` = method − own-mRNA, `diff_lo/diff_hi` = 2.5/97.5 % of a TF-level bootstrap (TFs resampled with replacement, B = 2000, seed 20261228), `median_diff`, `n_method_gt_own/lt_own`, bootstrap intervals of each mean. `comparability`: `comparable` = both computed here on the same cells; `partial` = method value is the published Table S2 value (authors' cell set, not reproduced) vs own-mRNA on the reconstructed cells. |
| `p04_dorothea_repro.tsv` | same | Reproduced DoRothEA AUROC vs Table S2 DoRothEA per `cell_set` × `regulons`: `n_tfs`, Pearson/Spearman, mean/max absolute difference, number within 0.01 / 0.05, means. |
| `p06_chea3_bench.json` | 06: ChEA3 per-library ROC/PR AUC (independent re-implementation). |
| `p06_selfmrna.tsv` | 06 own-mRNA baselines (`scripts/p06/selfmrna.py`, run `r06_selfmrna_v1`, `additional_condition`), evaluated with the 06 re-implementation evaluator (scaled rank in the candidate universe = union of TFs of the 6 libraries; negatives down-sampled; 5000 bootstraps, seed 1; library ranks identical to `r06_chea3_reimpl_v1`). `panel`: `A_set_membership_all946` (score = candidate TF symbol in the query gene set; same input as ChEA3, binary, NOT the continuous own-mRNA baseline), `A2_set_membership_on_B_queries` (same, on the 250 CREEDS human queries), `B_own_mrna_abs_cd_creeds_human` (score = abs(Characteristic Direction coefficient) of the candidate TF gene in a full signature recomputed from the GEO series matrix for the CREEDS v1.0 control/perturbation GSMs; different input information), `B2_own_mrna_abs_cd_contrast_ge0.5` (B restricted to queries whose recomputed top300 up + top300 down contain >=50% of the ChEA3 query set). `comparison_set`: `baseline_scorable` (baseline alone) or `common_with_<baseline>` (queries scored by both). `roc_auc`/`pr_auc` (method), `baseline_roc_auc`/`baseline_pr_auc` (baseline on the same queries), `diff_roc_method_minus_baseline`; `diff_full_roc` and `diff_full_roc_ci_lo/hi` = pooled (all-negative) AUROC difference and 95% percentile interval from a GSE cluster bootstrap (B=1000, seed 7); `frac_queries_method_rank_better` (share of queries where the method ranks the true TF strictly better). Per-query ranks in `runs/r06_selfmrna_v1/per_query_selfmrna.tsv`; signature log in `processed/p06/cd_signature_log.tsv`. |
| `p06_selfmrna_feasibility.tsv` | 06: per benchmark panel, whether a full signature of the same contrast is obtainable and whether a continuous own-mRNA baseline is directly comparable (reason). |
| `p06_selfmrna_summary_rows.tsv` | 06 rows for `selfmrna_summary.tsv` (diff = method − baseline ROC AUC; CI = GSE cluster bootstrap of the pooled AUROC difference). |
| `p07_b1_levels_vs_reported.tsv`, `p07_b1_pmid_overlap.tsv` | 07: DoRothEA A–E AUPRC on B1 (official accuracy function on distributed NES); B1 study PMIDs vs DoRothEA curated PMIDs. |
| `p07_selfmrna.tsv` | 07 B1 own-mRNA baseline (`scripts/p07/selfmrna.R`, run `r07_selfmrna_v1`, `additional_condition`). One row per `subset × row_set × method × metric × direction`. `subset`: `level_A`…`level_E` (candidate TF × experiment rows that DoRothEA level X scores) or `all_level_intersection` (rows scored by all of A–E; equals the level-A rows). `row_set`: `full` = all rows of the level (DoRothEA only, reference), `common` = rows where the candidate TF's own gene is in the contrast table (paired comparison). `method`: `DoRothEA_<level>` (distributed NES × −1, as in the authors' formatted table) or `own_mRNA` (−1 × limma z = qnorm(P/2)·sign(logFC) of the candidate TF's own gene in the same B1 contrast that produced the NES; exact symbol match; unmeasured = NA, not 0). `metric`: AUPRC (PRROC `auc.integral`) / AUROC (pROC). `direction`: `as_coded` (official `lib_accuracy.r`: non-perturbed rows are the PR foreground; primary), `intended` (perturbed TF as foreground, score −y; sensitivity), `direction_free` (AUROC, pROC direction auto). `estimate`: mean over seeds 1–5 of the official `activities2accuracy` (100 balanced down-samplings); `seed_sd`. Denominators: `n_experiments, n_studies` (GEO ids), `n_TFs` (candidate TFs in the rows), `n_perturbed_TFs` (official coverage), `n_rows, n_pos, n_neg`; `level_rows_total, level_rows_own_measured, own_coverage_rows, own_coverage_positives`. `own_estimate`, `diff_vs_own` = DoRothEA − own-mRNA on the same rows. Bootstrap (`subset` level_A, level_B, all_level_intersection with DoRothEA A/B/E): GEO-study cluster, paired (same resample and same down-sampling indices for both methods), B=2000, seed 20261228: `boot_mean_diff, ci_lo, ci_hi` (percentile 95%), `boot_prop_diff_gt0`, `B_used`, `boot_unit`. |
| `p08_rna_official_vs_reported.tsv` | 08: official RNA benchmark medians vs Supp. Fig. S3C (figure read). |

## Added for the manuscript (2026-12-28)

| File | Built by | Content |
|---|---|---|
| `exposure_performance.tsv` | `scripts/analysis/exposure_vs_performance.py` | One row per paper × panel × task × metric × evaluation set × method × route: performance `y`, exposure interval `x_lower`/`x_upper`, `x_status` (point / interval / structural zero / not assessed), N, c, u. |
| `exposure_performance_tests.tsv` | same | Per stratum: Spearman ρ (average ranks) or the reason it is not estimable / descriptive only. |
| `p01_prior_vs_merge.tsv` | `scripts/analysis/p01_prior_vs_merge.py` | 01 metaTF_Merge − metaTF_Prior on perturbations scored by both; GSE-cluster bootstrap (B=10000, seed 20261228). Exploratory. |
| `manuscript_values.tsv` | `scripts/manuscript/ms_values.py` | Every number quoted in the EN/JA manuscripts (key, formatted value, source). |

## Added for the own-mRNA re-analysis (2026-12-28, manuscript v2)

Differences are always method − own-mRNA baseline. `run_type` is `additional_condition` unless stated. Unknown values stay NA (never zero).

| File | Built by | Content |
|---|---|---|
| `p01_participation.tsv` | `scripts/analysis/p01_composition_v2.py` | 01, per method: fraction of evaluated perturbed and control cells that enter network fitting (from the method code); PISCES = expected ARACNe3 subsample share (cell IDs unrecoverable); structural zeros only for methods with no fitting. |
| `p01_composition_v2.tsv` | same | 01: Spearman ρ of perturbed-cell composition (author `TFs` cell count / dataset cells) with absolute AUROC (`kind=absolute_auroc`) or with the gain over a network-free comparator (`kind=gain_vs_no_fit`, `control`). CIs: dataset bootstrap, GSE bootstrap (B=10000, seed 20261228), leave-one-GSE-out range; `within_*`: within-dataset centred ranks ((rank − (n+1)/2)/n, average ties), datasets with <3 perturbations or no variation excluded (`within_datasets_excluded`). `reaggregated_author_output`. |
| `p01_overlap_swap.tsv` | `scripts/p01/overlap_swap_eval.py` (run `r01_overlap_swap_v1`) | 01 Dox TP53: cell AUROC (01 evaluator) per `model` (`merge_all`, `merge_rand1`, `merge_ctrlonly`, `prior`, later `merge_modelB`) × `eval_subset` (all 617 / rand1 in-fit 420 / out-of-fit 197 / swap sets A, B). rand1 fit cells reconstructed by `set.seed(1); sample(617, 420)` (R 4.3.3) and verified by a constant-gene fingerprint (0 violations vs 99–137 for 20 other seeds; `fingerprint.tsv` in the run). |
| `p01_overlap_diag_did.tsv` | same | Difference-in-differences (merge_rand1 − prior) in-fit minus out-of-fit, with descriptive within-class cell bootstrap (B=2000, seed 20261229). |
| `p01_overlap_swap_primary.tsv` | same (after model B) | Swap primary estimate: mean of (A: modelA − modelB) and (B: modelB − modelA), the four raw scores, and cell bootstrap CI; asserts that the same model on the same cells gives 0. |
| `p01_selfmrna_v2.tsv`, `p01_selfmrna_v2_coverage.tsv` | `scripts/p01/selfmrna_v2.py` | 01 own-mRNA cell AUROC per perturbation (log1p CP10k of the perturbed gene; candidates = GO TFs ∪ measured perturbed genes); coverage vs the authors' 174 perturbations. |
| `p01_selfmrna_compare.tsv` | `scripts/analysis/p01_selfmrna_compare.py` | 01 each method (author CSV) vs own-mRNA: pairwise sets and the 8-method common set; GSE bootstrap (B=2000). |
| `p02_selfmrna_boot.tsv` | `scripts/p02/selfmrna_boot_fast.py` (run `r02_selfmrna_v1`) | 02 KnockTF: pooled AUROC and calibrated AUPRC (π0=0.5, decoupler 1.2.0 metric functions, no down-sampling) for consensus/ulm and own-mRNA; PubMed-ID cluster bootstrap (B=2000, seed 20261228) of the difference. Point estimates in the manuscript are the official down-sampled medians (`/data/rba2/runs/r02_selfmrna_v1/selfmrna_summary.tsv`). |
| `p02_pmid_removal_affected.tsv` | `scripts/p02/intervention_pmid_affected.py` | 02: CollecTRI with evaluation-PMID-only edges removed; mean scaled rank original − removed on all experiments and on experiments whose TF lost an edge; 20 random same-size per-TF removals (median, min, max). |
| `p05_selfmrna.tsv` | `scripts/p05/selfmrna.py` (run `r05_selfmrna_v1`) | 05: per cell line × condition (authors' selection / selection removed / excluded only) × net (TFActProfiler, CollecTRI, each ± self-edges): ULM pooled AUROC and calibrated AUPRC (dc.bm `f_auc` steps, NaN-safe variant verified identical), own-mRNA from the raw layer, TF-cluster bootstrap (B=1000). Not computable rows recorded with reason. |
| `p08_selfmrna.tsv` | `scripts/p08/selfmrna.py` (run `r08_selfmrna_v1`) | 08 RNA benchmark: per statistic AUROC with decoupleRBench `calc_curve` re-implemented (abs score, filter_tn, 100 negative down-samplings, seed 420); official values alongside; GSE cluster bootstrap (B=1000) of method − own. |
| `selfmrna_summary.tsv` | `scripts/analysis/selfmrna_summary.py` | One row per paper × panel × metric × method: method value, own-mRNA value, difference, CI and its unit, denominators, rank without/with own-mRNA, own-mRNA selection note, whether the study had compared it. |
| `selfmrna_candidates_removed.tsv` | inline script (2026-12-28, from run summaries) | Per study/panel: candidates (or entries) removed because the own gene was not measured; for 05 the fraction of missing own-mRNA entries. |

## Round 4: further published benchmarks (2026-12-29)

Merged from the README fragments in `docs/audits/r4_*.md` (each fragment's wording kept). Rules: `docs/r4_prespec/README.md`.

| Table | Producer | Contents |
|---|---|---|
| `r4_selfmrna_all.tsv` | `scripts/analysis/r4_merge.py` | All `r4_<ID>_selfmrna.tsv` rows stacked, with `source_file` and `verdict` (method ahead / baseline ahead / not resolved when an interval exists; otherwise direction without interval). |
| `r4_overlap_map.tsv` | `r4_merge.py`, `r4_overlap_existing.py` | All `r4_<ID>_sources.tsv` rows; `overlap_key`, `n_candidates_sharing`, `gse`, `vs_first_round` (existing / new / unknown: TF × GEO series against DoRothEA B1, decoupleR RNA set, all KnockTF v1 profiles, GSE127202, GSE90063). |
| `r4_overlap_summary.tsv` | `scripts/analysis/r4_overlap_existing.py` | Per candidate: counts of TF–series pairs existing / new / unknown, number of source series and of new series. |
| `r4_primary.tsv` | `scripts/analysis/r4_primary.py` | Pre-specified primary comparison rows per candidate (from `docs/r4_prespec/<ID>.md`), with `label`, `group` (direct / nonhuman / nonhuman_additional / different_input) and `verdict`. Also written to `results/plot_data/ms_fig5_r4.tsv`. |

### From `docs/audits/r4_bartweb.md`
- `r4_bartweb_selfmrna.tsv`: Common columns. metric = true prediction rate (combined criterion, or top % only). method_value is filled only with the value reported in Fig. 3A (104/354); all others are NaN. diff/ci are all NaN (aggregate_only). The reference interval for the own-mRNA baseline is in notes.
- `r4_bartweb_repro.tsv`: Reproduction of the 512/354 selection, and a record that the method values cannot be recovered.
- `r4_bartweb_sources.tsv`: Correspondence table for the 512 experiments.

### From `docs/audits/r4_c010.md`
- `r4_c010_selfmrna.tsv`: Mean ranks per method and for the own-mRNA baseline, and mean differences, in C010 (TIGER) Fig. 3a/3b (round-4 common columns). figure_panel: Fig3a, Fig3b,
  Fig3a+3b (pooled), Fig3b_S2 (07 B1 overlap excluded), Fig3b_S1 (additional condition with the authors' own-expression filter removed). ci_lo/ci_hi are NA because there is only one source study.
- `r4_c010_repro.tsv`: Reproduction of the input matrix and VIPER, and check of the Wilcoxon stars in Fig. 3 (candidate_id, figure_panel, item, original, reproduced, tolerance, status).
- `r4_c010_sources.tsv`: GEO samples (GSM), controls, TF, perturbation type and overlap notes per evaluation unit (round-4 common columns).
- `results/plot_data/r4_c010_unit_ranks.tsv`: Per unit × method: rank of the perturbed TF (method_rank), own-mRNA rank (own_rank), difference, number of candidates k, 07 B1 overlap flag.

### From `docs/audits/r4_c013.md`
- `results/tables/r4_c013_selfmrna.tsv` — C013 (Minaeva 2025 Fig. 2C): MC-AUPRC/MC-AUROC (mean of 1000 iterations) of consensus and of the own-mRNA baseline per cell line × condition (authors_selection / selection_removed / excluded_only) × regulon.
  Common columns follow the round-4 format. `notes` records comparison (primary / secondary_top / secondary_selection_removed / other / all_method_common), the condition, the cell line, the value on the original set, the number of candidates, the fraction of exact zeros, the sensitivity value with zeros excluded, and intervals at the ENCSR/GSE unit level.
  `ci_lo/ci_hi` are paired bootstrap intervals over source-study units (PMID; ENCODE counts as one source) (NA with fewer than 5 units). `CollecTri_z8192729` is sensitivity analysis (d).
- `results/tables/r4_c013_repro.tsv` — For the 9 regulons × 3 cell lines × 4 metrics of Fig. 2C: value in the authors' distributed table, value in the main text, official-code re-run, re-implementation, difference, tolerance (0.005) and status.
- `results/tables/r4_c013_sources.tsv` — Correspondence table for the 364 KnockTF experiments in the 3 cell lines (DataSet ID, GSE/ENCSR, TF, perturbation method). `notes` records the original selection, membership in 02's 388/279, whether the experiment was evaluated in C013, the check against the KnockTF 2.0 web table, and the source key for resampling.
- `results/plot_data/r4_c013_per_unit.tsv` — Source-study-pooled MC metrics for the primary and secondary comparisons (unit_type=source_study_pooled) and the per-experiment scaled rank of the perturbed TF (unit_type=experiment_scaled_rank, 1 = top).

### From `docs/audits/r4_c015.md`
- `r4_c015_selfmrna.tsv`: Per-experiment ranks for C015 (VIPER). method_value = rank reported in Supplementary Tables 2/3, own_value = rank-equivalent value for the own-mRNA baseline (converted to the number of candidates N_orig), diff = own − method (positive = method ranks higher). Includes rows from an approximate re-run with bcellViper.
- `r4_c015_repro.tsv`: Original vs recomputed values for the DEG counts and msVIPER ranks in Table 2.
- `r4_c015_sources.tsv`: Sources, GSM and controls of the 6 experiments (for the overlap map).
- `results/plot_data/r4_c015_sensitivity.tsv`: Own-mRNA ranks for all combinations of design, normalization, probe aggregation, candidate set and direction.

### From `docs/audits/r4_c017.md`
- `r4_c017_selfmrna.tsv`: Common columns. metric = mrr100/mrr10/mrr50/hit10/hit50/hit100/top1pct/top5pct/top10pct/scaled_rank (mean of per-experiment values).
  notes records the baseline type (own |Log2FC|, −Log2FC, set membership), the candidate set (method-specific reduced set / common set of the 3 methods), and the marker PRIMARY for the primary comparison. G in figure_panel is the size of the method's input set.
- `r4_c017_repro.tsv`: Values read from Fig. 6 and re-aggregated values (Top-K counts, Top %, Hit@10, MRR@10).
- `r4_c017_sources.tsv`: Correspondence table for the 570 experiments (Sample_ID, GSE/ENCSR, PMID, ID in 02 format, whether included in 02's selection, duplicates within the same table, ranking column ID).

### From `docs/audits/r4_c018.md`
- `r4_c018_selfmrna.tsv` — C018 scRegulate Fig. 3B/S6: per-TF reported activity changes (Fig. S6A delta, S6B LFC, text P) alongside own-mRNA on the same 9,439 cells (aggregate_only, diff = NA); decoupleR ULM re-implementation vs own-mRNA cell AUROC (direct_partial_panel, secondary; post-hoc rows with High-MOI controls marked in notes); own-only TF-identification ranks (S4). Common r4 column schema.
- `r4_c018_repro.tsv` — original vs reproduced values (decoupleR S6A/S6B values, Table S2 cell/gene/TF counts, 10→9 TF reconciliation), tolerance and status.
- `r4_c018_sources.tsv` — overlap map rows (GSE90063 GSM per group and screen; overlap notes for papers 03 and 01).
- `results/plot_data/r4_c018_per_tf.tsv` — per-TF own-mRNA delta/LFC/P/AUROC with reported scRegulate and decoupleR values and decoupleR re-implementation AUROC/P.

### From `docs/audits/r4_c020.md`
- `results/tables/r4_c020_selfmrna.tsv`: Round-4 common columns. C020 has only aggregate_only rows (method_value = value reported in the original paper, own_value = own-mRNA baseline on the 03 matrix, diff/CI empty).
- `results/tables/r4_c020_repro.tsv`: Original and reproduced values. BITFAM and SCENIC were not reproduced (not_attempted_compute). Includes the check of the data description (numbers of cells, genes and TFs).
- `results/tables/r4_c020_sources.tsv`: Overlap table (one row per TF contrast).

### From `docs/audits/r4_gedi.md`
- `results/tables/r4_gedi_selfmrna.tsv`: Round-4 common columns. Primary rows = GEDI hyperellipsoid (run_type reported, Source Data) vs the own-mRNA baseline in the right-hand panels of Supplementary Fig. 11a/11b (p ≤ 1e-5),
  direct_partial_panel. Also includes rows for the other 9 methods, rows combining both directions, rows for all TFs (aggregate_only), and rows for re-implemented ulm/mlm vs own-mRNA (independent_reimpl, additional).
- `results/tables/r4_gedi_repro.tsv`: R1 (TF selection, per PCA setting) and R2 (per-TF and mean AUROC of the re-implemented decoupler methods vs the original).
- `results/tables/r4_gedi_sources.tsv`: Overlap table (one row per panel × TF contrast; cell overlap with 01 and 04 in notes).
- `results/plot_data/r4_gedi_threshold_curve.tsv`: Original-paper means per threshold (two GEDI variants, ulm, top-ranked method), and means of own-mRNA and re-implemented ulm on the reproduced TF set.

### From `docs/audits/r4_nonhuman.md`
- `r4_nonhuman_{mabrent,celest,hollandmouse}_selfmrna.tsv`: Round-4 common columns (candidate_id … notes). Non-human candidates, tabulated separately. celest rows with run_type=additional_condition use a substitute input based on GEO submission counts and are not included in the denominator of the direct comparison (comparison_class=not_recoverable). stratum is the part inside [ ] in figure_panel (all / LoF_mutant / LoF_RNAi / OE). For mabrent, diff is a difference in percentile points (method − own) or a difference in proportions.
- `r4_nonhuman_{...}_repro.tsv`: original_value, reproduced_value, abs_diff, tolerance, within_tolerance, run_type, notes.
- `r4_nonhuman_{...}_sources.tsv`: For the overlap map (candidate_id, figure_panel, source_study, accession, samples_or_cells, control, tf, perturbation_type, timepoint, contrast_id, cell_line, notes). For hollandmouse, all 458 CREEDS candidates are listed (which of them were used in Fig.3 is unknown).
- `results/plot_data/r4_nonhuman_mabrent_per_tf.tsv`: Method and own rank percentiles, direction, and own log2FC for 400 units (8 sets × 50 TFs).
- `results/plot_data/r4_nonhuman_celest_per_experiment.tsv`: Scaled ranks (mlm/ulm/wsum/own), own DE stat (after sign flip for OE), and stratum for 31 experiments.

### From `docs/audits/r4_regenrich.md`
- `r4_regenrich_selfmrna.tsv`: RegEnrich. (a) In the 2 recomputed experiments (plus the additional MYB), method = sum (Eq. 6) or the enrichment term only, own = own-DE term only. All use the same candidate set.
  (b) For all 12 ground truths, method = rank reported in Table 1 / Supplementary Table 2, own = own-DE rank among the default regulators (approximate). diff = own − method (positive = method ranks higher).
- `r4_regenrich_repro.tsv`: Original vs recomputed values for the FOXM1/BCL6 ranks in Table 1.
- `r4_regenrich_sources.tsv`: Samples, controls and contrasts of the 4 GEO series.
- `results/plot_data/r4_regenrich_variants.tsv`: Ranks, numbers of candidates and diagnostics (number of cases with NA enrichment p, number stuck at the lower bound) for the 3 variants.

### From `docs/audits/r4_search4.md`
- `docs/search_round4_selfmrna.tsv`: Round-4 search log. Columns: search_date, source, query, n_hits_examined, candidate_id, citation, doi, figure_panel, url, first_decision, reason.
  - Rows whose `candidate_id` starts with `Q-` are search-record rows (first_decision = `query_record`).
  - All other rows are candidate rows, and first_decision is one of include / exclude / already_compared / different_input / supplementary / unresolved.
  - For registered candidates, the responsible ID is written in reason.
- `docs/search_round4_selfmrna_preprints.tsv`: Candidates not yet peer reviewed (REGA-perturb). The columns above plus review_status, metric_direction_rule, fixed_direction_available, per_unit_values_available.

### From `docs/audits/r4_trapt.md`
- `r4_trapt_selfmrna.tsv`: Common columns. metric = "MRR (rank<=1500)" or "top-10 rate"; eval_unit = gene set (experiment × up/down) or experiment. own_value depends on the rank type given in notes (conservative bound / optimistic bound / post hoc proportional conversion).
- `r4_trapt_repro.tsv`: Reported and re-aggregated values for the Fig. 2a TF panel.
- `r4_trapt_sources.tsv`: Correspondence table for the 570 experiments (KnockTF v1 Sample_ID, GSE/ENCSR, PMID, ID in 02 format, whether in the TF panel).


## `p01_dox_dcp_rerun.tsv` (2026-12-29)
Producer: `scripts/p01/dox_dcp_rerun_eval.py`. Study 01, Dox dataset, eval unit TP53__Dox. One row per decoupleR method × prior (12 × 3) × metric (cell_auroc, cell_ap, nrank, ep).
Columns: `scoring_method`, `resource`, `method` (as in the authors' CSV), `metric`, `author_output_csv` (authors' distributed result/auc CSV), `official_rerun_official_eval` (official dcp.py rerun in r01_dox_patched_v1, scored by the official auc.py in r01_dox_dcp_eval_v1), `official_rerun_reimpl_eval` (same outputs scored by `scripts/rba2/p01_eval.py`), `abs_diff_vs_author`, `tolerance_0_02` (within: |diff| <= 0.02, boundary included, `scripts/rba2/repro.py`; outside; not comparable when either value is missing), `status` (finer grading kept from the first version: exact < 1e-9; within 0.001; differs; not produced by rerun), `missing_reason`. run_type: official code rerun vs author output. Supplementary Table S1d; counted separately from the 101 Zhu rows of `reproduction.tsv` (S1).
