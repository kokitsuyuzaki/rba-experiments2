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
| `p06_chea3_bench.json` | 06: ChEA3 per-library ROC/PR AUC (independent re-implementation). |
| `p07_b1_levels_vs_reported.tsv`, `p07_b1_pmid_overlap.tsv` | 07: DoRothEA A–E AUPRC on B1 (official accuracy function on distributed NES); B1 study PMIDs vs DoRothEA curated PMIDs. |
| `p08_rna_official_vs_reported.tsv` | 08: official RNA benchmark medians vs Supp. Fig. S3C (figure read). |

## Added for the manuscript (2026-12-28)

| File | Built by | Content |
|---|---|---|
| `exposure_performance.tsv` | `scripts/analysis/exposure_vs_performance.py` | One row per paper × panel × task × metric × evaluation set × method × route: performance `y`, exposure interval `x_lower`/`x_upper`, `x_status` (point / interval / structural zero / not assessed), N, c, u. |
| `exposure_performance_tests.tsv` | same | Per stratum: Spearman ρ (average ranks) or the reason it is not estimable / descriptive only. |
| `p01_prior_vs_merge.tsv` | `scripts/analysis/p01_prior_vs_merge.py` | 01 metaTF_Merge − metaTF_Prior on perturbations scored by both; GSE-cluster bootstrap (B=10000, seed 20261228). Exploratory. |
| `manuscript_values.tsv` | `scripts/manuscript/ms_values.py` | Every number quoted in the EN/JA manuscripts (key, formatted value, source). |
