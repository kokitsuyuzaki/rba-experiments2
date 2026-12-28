# A Retrospective Benchmark Audit of Transcription Factor Activity Inference

Koki Tsuyuzaki^1,2^ (ORCID: 0000-0003-3797-2148)

^1^ Data Science Core, Chiba University, 1-8-1 Inohana, Chuo, Chiba, Chiba 260-8670, Japan.

^2^ Omics AI Research Team, Advanced General Intelligence in Science Program (AGIS), TRIP Headquarters, RIKEN, 2-1 Hirosawa, Wako, Saitama 351-0198, Japan.

**Corresponding author:** Koki Tsuyuzaki (koki.tsuyuzaki@gmail.com)

---

## Abstract

**Background.** The activity of a transcription factor (TF) is rarely measured; it is inferred from the expression of the genes it regulates, and inference methods are judged by whether they single out the TF an experiment knocked down or overexpressed. If those experiments also helped to build the method, benchmarks could reward reuse rather than accuracy. Does more reuse go with higher reported performance, and do published conclusions hold once it is removed?

**Results.** We reproduced eight published benchmarks under their own conditions; {{rep_match_total}} of {{rep_total}} comparable reported values agreed within tolerance. We asked whether evaluation information could enter each method through the evaluated experiment itself, other experiments on the same TF, or fitting on the evaluation cells. The first two could rarely be traced to individual experiments; the third was almost universal among single-cell network methods, leaving too little contrast to relate reuse to performance across methods. Within one method, adding a network learned from the evaluation cells raised accuracy on {{pm_n_merge_higher}} of {{pm_n_pairs}} perturbations. Removing evidence drawn only from evaluation studies barely changed a curated resource's accuracy. Two simpler features acted more consistently: no single-cell method beat the perturbed TF's own mRNA, and removing TFs from their own target lists lowered accuracy for every resource tested.

**Conclusions.** Reuse of evaluation information is common in this literature, but published benchmarks cannot show whether it inflates performance. That requires experiments varying only how much evaluation data a method sees, and resources recording where their evidence came from.

## Keywords

Transcription factor activity; Benchmarking; Data leakage; Gene regulatory network; Perturbation; Single-cell transcriptomics; Reproducibility; Research on research

---

## Background

Transcription factors (TFs) switch genes on and off, and how strongly a TF is acting in a cell or sample — its activity — is usually not observed. It is inferred instead from the expression of the genes the TF is thought to regulate. Inference methods combine an expression profile with regulatory knowledge, either a curated collection of TF–target relationships such as DoRothEA [@garciaalonso2019] or CollecTRI [@mullerdott2023], or a network learned from expression data, as in SCENIC [@aibar2017] and in the regulons used by VIPER [@alvarez2016]. They return one activity score per TF and sample [@badiaimompel2022]. Because true activity is unknown, methods are compared on experiments in which a known TF was knocked down, knocked out or overexpressed: a good method gives that TF the most extreme score [@garciaalonso2019; @holland2020; @badiaimompel2022; @zhu2026]. Success is summarised by the area under the receiver operating characteristic curve (AUROC) or under the precision–recall curve (AUPRC); an AUROC of 0.5 is chance and 1 is perfect.

This logic holds only if the method has not already learned from the experiment it is tested on, a problem known in machine learning as leakage [@kaufman2012; @kapoor2023]. For TF activity, evaluation information can enter in three ways (Fig. 1a). In *same-experiment reuse*, the evaluated experiment is itself evidence for the TF's targets, for example when a curated edge cites the very knockdown study used in the benchmark. In *same-TF knowledge*, targets come from other experiments that perturbed the same TF, as in databases of knockdown signatures [@feng2020]; this is not the evaluation data, but it favours well-studied TFs. In *fitting on evaluation data*, a network or its parameters are learned from the evaluation cells or samples themselves. Two further features are not information about the evaluation as such, but act in a similar direction: listing a TF as its own target (a self-edge) lets the TF's own mRNA enter its score, and some benchmarks keep only evaluation units in which the TF's own mRNA moved in the expected direction. Whether any of these is acceptable depends on the claim: describing the cells one is given may legitimately use those cells, whereas a claim about predicting new samples should not depend on them.

Independent comparisons have re-run methods under shared conditions and found that rankings depend on the data and the resource [@holland2020; @zhu2026], in line with general guidance on benchmarking [@weber2019]. Such comparisons answer which method is most accurate under the conditions chosen. They cannot say whether a particular paper's conclusion, reached with that paper's data, comparators and accuracy measure, depended on reuse of evaluation information, because replacing those choices replaces the claim. How often evaluation information is reused in this literature has also not been documented.

We therefore kept each paper's own benchmark. Following a reanalysis of recommender-system benchmarks that preserved each paper's evaluation and added what was missing [@dacrema2019], we reproduced eight TF activity benchmarks under their published conditions, recorded for each method and each of the three ways whether evaluation information could have entered, and then changed one information source at a time on fixed evaluation units. We asked how often evaluation information is reused, whether more reuse goes with higher reported performance on the same task, and whether the original conclusions hold. Each of these questions could be answered in the negative.

## Results

### 1. Eight benchmarks, reproduced under their own conditions

The eight studies comprise four papers that introduced a method or resource, two that introduced a resource together with a benchmark, and two independent comparisons (Table 1). We refer to them by first author or by the resource they introduced. They use different evaluation data — single-cell CRISPR screens, bulk knockdown experiments collected from the literature, and pseudobulk profiles from a genome-scale screen [@replogle2022] — so results are reported per study and are never pooled.

**Table 1 | The audited studies, what we ran, and agreement with reported values.** Tolerance: half the last displayed digit when re-aggregating distributed outputs; 0.02 for reruns and for values read from figures.

| Study | Comparison audited | Evaluation data | What we ran | Values compared | Within tolerance |
|:--|:--|:--|:--|--:|--:|
| Zhu benchmark [@zhu2026] | 8 single-cell methods | 17 single-cell perturbation datasets, {{p01_n_pert}} perturbations | Authors' outputs re-aggregated; official pipeline rerun for one method on {{p01_ulm_ds_n}} datasets; metaTF rerun on one dataset | {{rep_01_n}} | {{rep_01_match}} |
| CollecTRI study [@mullerdott2023] | CollecTRI vs other resources | {{p02_n_eval_exp}} knockdown experiments | Official benchmark rerun | {{rep_02_n}} | {{rep_02_match}} |
| Holland comparison [@holland2020] | 4 tools on single-cell data | 3 perturbation datasets | Recomputed from distributed scores | {{rep_03_n}} | {{rep_03_match}} |
| metaTF study [@hu2025] | metaTF variants | Authors' benchmark | Not reproduced; metaTF rerun only within the Zhu benchmark | — | — |
| TFActProfiler study [@sugimoto2026] | TFActProfiler vs CollecTRI | Knockdown pseudobulk, 4 cell lines | Benchmark rerun on 2 of 4 cell lines | — | — |
| ChEA3 study [@keenan2019] | 6 gene-set libraries | 946 single-TF perturbation signatures | Independent re-implementation | {{rep_06_n}} | {{rep_06_match}} |
| DoRothEA study [@garciaalonso2019] | Confidence levels A–E | 130 knockdown and overexpression experiments | Re-aggregated with the official accuracy function | {{rep_07_n}} | {{rep_07_match}} |
| decoupleR study [@badiaimompel2022] | 17 scoring methods | 92 perturbation experiments | Official benchmark rerun | {{rep_08_n}} | {{rep_08_match}} |

In the six studies where reported values could be compared directly, {{rep_match_total}} of {{rep_total}} agreed within tolerance (Fig. 1b,c). The exceptions came from one source. In the CollecTRI study, CollecTRI itself was reproduced (AUROC {{p02_col_auroc}} against a reported {{p02_col_auroc_rep}}), but the resources it was compared with have changed since publication: {{rep_02_within_2x_tol}} of their values were within twice the tolerance and {{rep_02_mismatch}} was outside it. In the Zhu benchmark, the official pipeline reproduced the authors' per-perturbation values in {{p01_ulm_ds_ok}} of {{p01_ulm_ds_n}} datasets; in the remaining one, its cell filter dropped one perturbed TF. For the metaTF and TFActProfiler studies we did not reproduce the published figures, and the analyses of those methods below are labelled as additional conditions. Reproduction also exposed one evaluator error: the DoRothEA study's AUPRC function treats the non-perturbed TFs as the positive class. With the intended direction, AUPRC is higher (level A {{p07_int_A}} instead of {{p07_A_ours}}; level E {{p07_int_E}} instead of {{p07_E_ours}}), and the order of the levels is unchanged.

<!-- FIGURE 1 -->

### 2. Reuse of evaluation information is common but rarely traceable to single experiments

For each study, method and way of entry we counted the evaluation units — perturbations, experiments or datasets — in which evaluation information had *confirmed* entry, in which entry was *refuted* by documentary evidence, in which it was *impossible* (for example, a resource built before the evaluation data were published), and in which it was *unknown*. Unknown units were never counted as unexposed. The fraction of exposed units therefore lies in an interval: its lower end counts only confirmed units and its upper end adds the unknown ones (Fig. 2).

Fitting on evaluation data was easy to trace, because it can be read from code. In the Zhu benchmark, {{p01_c_conf}} of {{p01_c_methods}} methods fit a network or adapt prior weights on all cells of each evaluation dataset; the exception is decoupleR with a fixed CollecTRI network. In the Holland comparison, SCENIC infers its network on each evaluation dataset and the other three tools do not.

Same-experiment reuse was mostly unresolved rather than absent. For the CollecTRI-based methods in the Zhu benchmark, the {{p01_A_ref}} perturbations from evaluation studies with a PubMed identifier were never cited as evidence in CollecTRI, but {{p01_A_u}} perturbations came from a study without one, leaving an interval from 0 to {{p01_A_hi}}. The corresponding upper limits were {{p07_A_hi}} for DoRothEA on its own benchmark and {{p06_A_hi}} for the co-expression library in ChEA3, whose RNA-seq training samples are not listed. For CollecTRI on its own knockdown benchmark, for TFActProfiler and for the prior network of metaTF, exposure was unknown for every unit, because the evidence or training samples are not documented at the level of individual experiments. In total, of {{n_expo_rows}} combinations of study, method and way of entry, {{n_expo_conf_rows}} had confirmed exposure, {{n_expo_sz_rows}} were impossible by construction and {{n_expo_unknown_rows}} contained unknown units (Supplementary Table S1).

<!-- FIGURE 2 -->

### 3. Too little contrast to relate reuse to performance across methods

The central question was whether methods with more reuse report higher performance on the same task. We compared methods only within one study, task, accuracy measure and set of evaluation units, and computed a rank correlation only where every method's exposure was known exactly. Of {{n_strata}} such comparisons, {{n_strata_ne}} could not be estimated: exposure was an interval for some methods, identical for all of them, or recorded only for the benchmark as a whole. The other {{n_strata_desc}} gave descriptive values only (Supplementary Table S2).

The largest single-cell benchmark shows why. In the Zhu benchmark, seven of the eight methods fit on the evaluation cells (Fig. 3a,b). The single method that does not, decoupleR, ranked fourth both on the perturbations each method could score and on the {{p01_n_common}} perturbations all eight could score. The Spearman correlation between fitting and mean AUROC was {{rho01_own}} in both settings, but with one unexposed method it only records where that method happens to rank; it is not evidence that reuse and performance are unrelated. The Holland comparison has the mirror image, a single exposed method: SCENIC was below the best fixed-network tool on all three datasets, but above some fixed-network tools on the day-7 data (Fig. 3c).

<!-- FIGURE 3 -->

### 4. Changing one information source within a method

Contrasts within one method avoid comparing unlike methods. The Zhu benchmark reports metaTF in two forms: one uses a prior network only, the other adds a network inferred from the evaluation cells; the original paper presents this comparison in its Figure 5A and Table S5 [@zhu2026]. On the {{pm_n_pairs}} perturbations scored by both forms, adding the evaluation-cell network raised AUROC in {{pm_n_merge_higher}} (mean {{pm_merge}} against {{pm_prior}}; difference {{pm_diff}}, 95% interval {{pm_ci}} when the {{pm_n_source_groups}} source studies were resampled; Fig. 4a). The added network also changes the network structure, so this difference bounds from above what fitting on evaluation data contributes to metaTF; it is not a clean estimate of it. This comparison was added after the other results had been seen and is exploratory.

To separate fitting on the evaluation cells from the network change, we refitted metaTF on one dataset (Dox, {{p01_c_npert}} TP53-perturbed and {{p01_c_nctrl}} control cells) using only the control cells, while scoring all {{p01_c_nall}} cells as before. AUROC fell from {{p01_c_all_auroc}} to {{p01_c_ctrl_auroc}} (AUPRC {{p01_c_all_ap}} to {{p01_c_ctrl_ap}}). Fitting on the same number of randomly drawn cells gave {{p01_c_rand1_auroc}}, so the fall is not explained by using fewer cells (Fig. 4b). This is one perturbation with one random draw, and no uncertainty can be attached to it.

For a curated resource we removed the evidence most likely to be same-experiment reuse. Of {{p02_edges_total}} CollecTRI edges, {{p02_edges_cite}} cite at least one of the {{p02_n_eval_studies}} studies that supplied the CollecTRI study's evaluation experiments, and {{p02_edges_drop}} have no other evidence. Removing those {{p02_edges_drop}} edges lowered the scaled-rank score of the perturbed TF by {{p02_arem}} (95% interval {{p02_arem_ci}}; Fig. 4c), slightly more than the largest drop among {{p02_null_reps}} removals of the same number of random edges ({{p02_null_max}}). On the {{p02_n_common}} experiments that both CollecTRI and DoRothEA could score, CollecTRI's advantage was {{p02_diff}} {{p02_diff_ci}} before and {{p02_diff_a}} {{p02_diff_a_ci}} after the corresponding edges were removed from both resources. Evidence from text mining could not be traced to individual experiments, so this removal is incomplete.

Two published design choices were made while results on the benchmark were visible: CollecTRI's rule for assigning activating or repressing signs, and DoRothEA's confidence levels. We split the evaluation studies into halves {{p02_sign_S}} times, chose the best option on one half and evaluated it on the other. On the held-out half, CollecTRI's published rule scored {{p02_sign}} AUROC above the rule chosen on the other half ({{p02_sign_ci}}), and it was itself the choice in {{p02_sign_pub_n}} of {{p02_sign_S}} splits. For DoRothEA, level A scored {{p07_selA}} above the design chosen on the other half ({{p07_selA_ci}}), although level A was chosen in only {{p07_ch_A}} splits; designs combining two or three curated databases were chosen more often. The chosen design scored {{p07_opt}} {{p07_opt_ci}} higher on the half used to choose it than on the other half. The published choices were therefore neither better nor worse than choices made on independent data, and scores on the data used for a choice overstate its performance elsewhere.

<!-- FIGURE 4 -->

### 5. Comparisons restricted to evaluation units every method can score

Methods differ in which perturbations they can score, mainly because a TF must be present in a method's network. A ranking computed on different units for different methods mixes accuracy with coverage. In the Zhu benchmark, the number of perturbations scorable by a single method had a median of {{p01_k1_median}}; requiring all eight methods left {{p01_n_common}} of {{p01_n_pert}} (Fig. 5a). On these {{p01_n_common}}, metaTF remained first (mean AUROC {{p01_metatf_com}}), while scMINER ({{p01_scminer_com}}) and pySCENIC ({{p01_pyscenic_com}}) exchanged second and third place (Fig. 5b). In the CollecTRI study, {{p02_n_common}} of the {{p02_n_exp}} experiments scorable by CollecTRI could also be scored by DoRothEA; in the Holland comparison, {{p03_ps_common}} of {{p03_ps_full}} perturbed TFs in the Perturb-seq data and {{p03_cri_common}} of {{p03_cri_full}} in the CRISPRi data were covered by all four tools (Fig. 5c). Rankings on such small common sets are fragile: in the Holland comparison, all {{p03_npairs_cross0}} of {{p03_npairs}} pairwise differences between tools had resampling intervals that included zero when perturbed TFs were resampled.

<!-- FIGURE 5 -->

### 6. The TF's own mRNA and self-edges

In all but one dataset of the Zhu benchmark, a perturbation is kept only if the perturbed TF's own mRNA changed in the expected direction. We therefore scored each cell by that mRNA alone. No method exceeded this baseline (Fig. 6a). Differences in mean AUROC ranged from {{om_metatf}} {{om_metatf_ci}} for metaTF to {{om_scregulate}} {{om_scregulate_ci}} for scRegulate, and the interval lay entirely below zero for {{om_n_ci_below0}} of {{om_n_methods}} methods. The baseline is favoured by the way perturbations were selected, so this shows how much of the signal needs no regulatory knowledge at all, not that the methods fail.

Self-edges carry part of that signal into activity scores. Removing them lowered AUROC in every setting we tested (Fig. 6b): by {{c01_self}} {{c01_self_ci}} for CollecTRI and by {{t01_self}} {{t01_self_ci}} for TFActProfiler on the Zhu data, and, on the TFActProfiler study's knockdown data, by {{kb_cs_k562}} {{kb_cs_k562_ci}} (K562) and {{kb_cs_rpe1}} {{kb_cs_rpe1_ci}} (RPE1) for CollecTRI and by {{kb_ts_k562}} {{kb_ts_k562_ci}} and {{kb_ts_rpe1}} {{kb_ts_rpe1_ci}} for TFActProfiler. In TFActProfiler, all {{t_nself}} self-edges carry the same weight, {{t_selfw}}, which exceeds {{t_pct_below}}% of the other weights (median {{t_medw}}); this is stated in the software documentation but not in the paper.

On the two cell lines we reran, TFActProfiler reached AUPRC {{kd_t_k562}} (K562) and {{kd_t_rpe1}} (RPE1), against {{kd_c_k562}} and {{kd_c_rpe1}} for CollecTRI. These values are not a reproduction of the published figure, which averages four cell lines. On the experiments both networks could score, the difference in pooled AUROC was {{kb_tc_k562}} {{kb_tc_k562_ci}} (K562) and {{kb_tc_rpe1}} {{kb_tc_rpe1_ci}} (RPE1) when perturbed TFs were resampled, and {{kb_tcn_k562}} {{kb_tcn_k562_ci}} and {{kb_tcn_rpe1}} {{kb_tcn_rpe1_ci}} without self-edges. The gain of TFActProfiler's learned weights over the same edges with equal weights shrank from {{kb_tu_k562}} to {{kb_tun_k562}} (K562) once self-edges were removed. On the Zhu data, TFActProfiler did not differ from CollecTRI ({{t01_vs_col}} {{t01_vs_col_ci}}, {{t01_n}} perturbations) and was below the own-mRNA baseline ({{t01_vs_om}} {{t01_vs_om_ci}}).

<!-- FIGURE 6 -->

### 7. Which original claims survived

Table 2 summarises the audited claims. Claims about the direction of a ranking mostly held: CollecTRI stayed ahead of DoRothEA, metaTF stayed first, and the published sign rule and confidence design were not beaten on held-out data. What changed was the strength of the claims. Superiority claims that rest on few TFs were often not supported once TFs or source studies were resampled; in the Holland comparison, DoRothEA's lead over SCENIC on the day-7 data was {{p03_ds}} {{p03_ds_ci}}, although DoRothEA ranked first in {{p03_best}}% of resamples. In the decoupleR study, the claim that consensus, mlm and ulm are the best scoring methods refers to a ranking pooled over RNA and phosphoproteomic data; on the RNA data alone, mlm ({{p08_rna_top1_v}}) and the consensus ({{p08_rna_top2_v}}) led and ulm ranked {{p08_ulm_rank}}th of {{p08_n_methods}}, as in the paper's own supplementary figure. In the ChEA3 study, the co-expression library did not outperform its tissue-expression counterpart more on evaluation signatures that could overlap its training samples than on those that could not (difference of differences {{p06_did}} {{p06_did_ci}}). The claim-by-claim evidence is in Supplementary Table S3.

**Table 2 | Original claims after reproduction and controlled changes.**

| Study | Original claim | What we changed | Result | Outcome |
|:--|:--|:--|:--|:--|
| Zhu benchmark | metaTF ranks first of eight methods | Units scorable by all methods ({{p01_n_common}}) | first ({{p01_metatf_com}}) | held |
| Zhu benchmark | pySCENIC ranks second | Units scorable by all methods | third ({{p01_pyscenic_com}}; scMINER {{p01_scminer_com}}) | changed |
| Zhu benchmark | Methods recover the perturbed TF's activity | TF's own mRNA as baseline | no method above it; best {{om_metatf}} {{om_metatf_ci}} | not shown beyond the baseline |
| Zhu benchmark | Adding an inferred network improves metaTF | Network fitted on control cells only (one dataset) | {{p01_c_all_auroc}} → {{p01_c_ctrl_auroc}}; random cells {{p01_c_rand1_auroc}} | weakened; no uncertainty estimable |
| CollecTRI study | CollecTRI outperforms DoRothEA | Common units; evaluation-study edges removed from both | {{p02_diff}} {{p02_diff_ci}} → {{p02_diff_a}} {{p02_diff_a_ci}} | held |
| CollecTRI study | Published sign rule | Rule chosen on independent halves | {{p02_sign}} {{p02_sign_ci}} | held |
| Holland comparison | DoRothEA best on Perturb-seq day 7 | Perturbed TFs resampled | {{p03_ds}} {{p03_ds_ci}} against SCENIC | not statistically supported |
| Holland comparison | DoRothEA and D-AUCell best on CRISPRi | Perturbed TFs resampled | D-AUCell − SCENIC {{p03_as}} {{p03_as_ci}} | not statistically supported |
| TFActProfiler study | TFActProfiler outperforms CollecTRI | Self-edges removed from both; TFs resampled | K562 {{kb_tcn_k562}} {{kb_tcn_k562_ci}} | direction held; not statistically supported |
| TFActProfiler study | Learned weights add to the edge set | Self-edges removed | K562 {{kb_tu_k562}} → {{kb_tun_k562}} | weakened |
| ChEA3 study | Integrated ranking beats single libraries | Split by possible overlap with training samples | {{p06_did}} {{p06_did_ci}} | held; no sign of a reuse effect |
| DoRothEA study | Levels A–B outperform level E | Design chosen on independent halves; corrected evaluator | {{p07_selA}} {{p07_selA_ci}}; order unchanged | held |
| decoupleR study | consensus, mlm and ulm are the best scoring methods | RNA data only | {{p08_rna_top1}} and {{p08_rna_top2}} lead; ulm {{p08_ulm_rank}}th of {{p08_n_methods}} | holds pooled; differs on RNA alone |

## Discussion

Evaluation information is reused often in TF activity benchmarks, but in ways that the published record does not allow us to relate to reported performance. Fitting on the evaluation cells is a design feature of most single-cell network methods, so almost every method in the largest benchmark shares it; reuse of the evaluated experiments, or of other experiments on the same TF, usually remains an open interval because evidence and training samples are not documented per experiment. Within single methods, the evidence points one way — adding a network learned from the evaluation cells raised metaTF's accuracy across many perturbations, and one restriction experiment pointed in the same direction — but it is not a dose–response. The effects that were large and consistent came from two simpler features, the TF's own mRNA and self-edges.

### Why the central question could not be answered

A comparison across methods can only detect an effect of reuse if methods differ in reuse. In the benchmarks we audited they mostly do not: when seven of eight methods fit on the evaluation cells, any correlation reduces to where the eighth happens to rank. A null correlation would have been equally uninformative. Earlier independent comparisons reported that rankings depend on the dataset and the regulatory resource [@holland2020; @zhu2026]; our results suggest that part of this dependence is tied to how much each method sees of the data it is judged on, but the published benchmarks cannot separate that from differences between methods. General accounts of leakage list the same mechanisms [@kaufman2012; @kapoor2023]; what the TF activity literature adds is that the most common mechanism is also built into the methods, and the others are hidden by missing provenance.

### Features outside the three ways of reuse

The perturbed TF's own mRNA is a strong baseline because several benchmarks select evaluation units on it, and self-edges route that signal into activity scores. Neither is leakage in the strict sense, and both can be appropriate when the aim is to describe cells. They do, however, raise every resource we tested by amounts comparable to the differences between methods, and they favour resources that include self-edges. A benchmark that reports neither the own-mRNA baseline nor how self-edges were handled cannot show that a method infers activity from regulatory knowledge rather than from the TF's transcript.

### What benchmarks should report

Four practices would make such claims checkable: reporting, for every evaluation experiment, whether it or other experiments on the same TF contributed evidence or training data; reporting the TF's own mRNA as a baseline and results with and without self-edges; quantifying uncertainty with the perturbed TF or source study as the resampling unit, because benchmarks contain few TFs; and choosing rules, thresholds and designs on data that are not then used to report their performance.

### Limitations

The audit covers eight studies chosen from {{lit_incl}} eligible candidates and is not a census. Exposure intervals for reuse of the evaluated experiments and of same-TF knowledge are wide because sample-level provenance is not available, and we did not replace intervals by point estimates. The removal of evaluation-study evidence from CollecTRI is approximate, because text-mined evidence could not be traced to individual experiments. The restriction of metaTF to control cells is a single perturbation with one random draw. The comparison between the two forms of metaTF is exploratory, and the added network changes structure as well as information. Values read from figures carry reading error. The TFActProfiler benchmark was rerun on two of four cell lines. Several analyses were added after earlier results had been seen; they are labelled as exploratory. The author is a co-author of one audited study (see Competing interests); excluding that study leaves {{n_expo_rows_no05}} of {{n_expo_rows}} exposure records, and {{n_strata_ne_no05}} of the remaining {{n_strata_no05}} comparisons of exposure and performance still cannot be estimated.

### What is needed next

Estimating how performance depends on reuse requires varying reuse while holding everything else fixed. For fitting on evaluation data, the evaluation cells, the numbers and composition of perturbed and control cells, the inference method and the evaluator would be fixed, and the fraction of evaluation cells among the cells used to build the network would be varied from zero to one, with preprocessing and tuning also kept away from the evaluation cells at zero overlap and with repeated random draws at each step. We did not run this experiment. For the other two ways, the prerequisite is provenance: resources that record, for every edge and weight, which experiments it came from.

## Conclusions

Benchmarks of TF activity inference often let methods learn from the experiments they are judged on, but the published record does not allow anyone to say whether this raises reported performance: most methods share the same kind of reuse, and the rest of the reuse is undocumented. Most published rankings were reproduced and their direction mostly held, but many superiority claims rest on few TFs and are not statistically supported. Simple features — the perturbed TF's own mRNA and TFs listed as their own targets — explain more of the signal than is usually acknowledged. Estimating the effect of reuse will need experiments that vary it directly and resources that document where their evidence came from.

---

## Methods

**Study identification and selection.** We searched Europe PMC, PubMed and Crossref, and followed citations, recording {{lit_queries}} queries. These identified {{lit_cand}} candidate studies, of which {{lit_incl}} used known TF perturbations quantitatively to support a comparative claim about methods or resources. We audited eight, chosen to cover single methods, resources and independent comparisons for which code or distributed outputs were available. The search log, screening decisions and reasons are provided with the code. The author is a co-author of the TFActProfiler study [@sugimoto2026]; it was audited with the same rules as the others, its critical findings are reported, and aggregate counts are given with and without it.

**Reproduction.** Every value is labelled by how it was obtained: reported in the original paper, re-aggregated from the authors' distributed outputs, produced by rerunning the official code (with environment-only fixes where needed), produced by an independent re-implementation, or computed under a condition the original paper did not include. Tolerances were fixed before comparison: half the last displayed digit for re-aggregation, and 0.02 for reruns and for values read from figures. A difference between an unreproduced original value and a value under other conditions was never interpreted as an effect of reuse. Where the official code needed a fix that changes results, the fixed code was used for both the original and the changed condition, so that the fix is not counted as an effect. All reproduced values are in Supplementary Table S4.

**Evaluation data and scoring in each study.** In the Zhu benchmark [@zhu2026], each of {{p01_n_pert}} perturbations in 17 single-cell datasets is scored by how well the perturbed TF's activity separates perturbed from control cells (cell AUROC); in all but one dataset, a perturbation is kept only if the perturbed TF's own mRNA changed in the expected direction, and cells without a detectable perturbation are removed with Mixscape [@papalexi2021]. In the CollecTRI study [@mullerdott2023], knockdown experiments from KnockTF [@feng2020] with a log fold change of the TF below −1 are scored by the rank of the perturbed TF among all TFs. The Holland comparison [@holland2020] scores single-cell Perturb-seq [@dixit2016] and CRISPR interference data by AUROC pooled over contrasts. The ChEA3 study [@keenan2019] ranks TFs for 946 perturbation signatures from the Gene Expression Omnibus (GEO). The DoRothEA study [@garciaalonso2019] scores 130 bulk perturbation experiments by balanced AUPRC for each confidence level. The decoupleR study [@badiaimompel2022] scores 92 experiments with 17 statistics. The TFActProfiler study [@sugimoto2026] scores knockdown pseudobulk profiles from a genome-scale Perturb-seq screen [@replogle2022]. metaTF [@hu2025] combines a prior network with a network inferred from the cells being analysed with PIDC [@chan2017] and scores activity with VIPER [@alvarez2016].

**Recording exposure.** For every study, method and way of entry, we recorded the number of evaluation units N and, among them, the numbers confirmed, unknown, refuted and impossible, with the evidence for each. Same-experiment reuse was confirmed only when a resource cited the same experiment for the perturbed TF; a match of publication and TF alone was recorded as unknown, because one publication can report several experiments. Same-TF knowledge counted other perturbations of the same TF used as evidence or training data. Fitting on evaluation data was confirmed when the code fitted networks, weights or parameters on the evaluation cells or samples. An entry was recorded as impossible only when it could be shown, for example by publication dates or by data type (microarray signatures cannot be among RNA-seq training samples). The exposed fraction is reported as the interval from confirmed/N to (confirmed + unknown)/N, and the traced fraction as (N − unknown)/N. Unknown units were never set to zero, intervals were never replaced by midpoints, and exposure was never inferred from performance. When N = 0 the fraction is not estimable. The full record is Supplementary Table S1.

**Exposure and performance.** One point is one method within one study, task, accuracy measure and evaluation set; different measures and tasks were not pooled. Spearman's correlation, with average ranks for ties, was computed only when every method's exposure was a single known value, and was labelled descriptive when one exposure group contained a single method or there were fewer than four methods. Evaluation units that share a control group or a random seed were not treated as independent. The analysis and the reason each comparison could not be estimated are in Supplementary Table S2.

**Changing one information source.** Each change was evaluated on fixed evaluation units with the same scoring method and evaluator before and after. (i) For CollecTRI, we removed all publication identifiers of the evaluation studies from the evidence of every edge and deleted the edges left without evidence; the null distribution came from {{p02_null_reps}} removals of the same number of randomly chosen edges, matched by TF. The comparison with DoRothEA removed, from DoRothEA, edges whose only evidence was curated and whose curated publications were all evaluation studies. Signs were not rebuilt with the original sign pipeline. (ii) For rule and design selection, the evaluation studies were split into halves {{p02_sign_S}} times; the best of the candidate rules (CollecTRI) or of the published confidence definitions (DoRothEA) was chosen on one half and evaluated on the other. (iii) For metaTF, the network was refitted on control cells only, or on the same number of randomly drawn cells (one draw), and activity was scored on all cells. (iv) The two forms of metaTF were compared on the authors' per-perturbation outputs. (v) In the ChEA3 study, the per-signature advantage of the co-expression library over the tissue-expression library was compared between RNA-seq signatures, which could overlap the co-expression training samples [@lachmann2018], and human microarray signatures, which could not; this comparison is observational. Paired results are in Supplementary Table S5.

**Common evaluation sets, own-mRNA baseline and self-edges.** A common set contains the evaluation units that every method in a subset can score. The own-mRNA baseline scores each cell by the expression of the perturbed TF's own gene, with the sign expected for the perturbation. Self-edges were removed by deleting every edge whose source and target were the same gene, without changing other weights. The TFActProfiler benchmark was rerun on the K562 and RPE1 pseudobulk profiles with the study's preprocessing and the decoupler benchmark function, using ULM and z-score scoring.

**Uncertainty.** Intervals come from paired resampling of the source study (PubMed or GEO identifier), of the dataset or of the perturbed TF, according to the unit of each analysis, with 2,000 resamples unless stated otherwise; the comparison of the two forms of metaTF used {{pm_B}} resamples (random seed {{pm_seed}}) and the TFActProfiler knockdown analysis 1,000. For split-half analyses, the 2.5th and 97.5th percentiles describe the distribution over splits and are not confidence intervals. No correction for multiple comparisons was applied; the analyses are descriptive.

**Software.** decoupler-py 2.1.1, and 1.2.0 for the official CollecTRI benchmark; R 4.5 with decoupleR 2.16 and decoupleRBench 0.1.0 for the decoupleR benchmark; scATFR 0.1.9 with PIDC for metaTF; pertpy for Mixscape; scikit-learn for AUROC and AUPRC. Conda environment files and the minimal patches applied to official code are provided with the code. Every number quoted in this manuscript is listed with its source table in Supplementary Table S6.

---

## Supplementary information

**Additional file 1.** `RBA2_supplementary_tables.xlsx` (XLSX). *Supplementary Tables S1–S6.* S1, exposure record for every study, method and way of entry, with evidence; S2, comparisons of exposure and performance and the reason each could or could not be estimated; S3, audited claims and their evidence; S4, reproduced values with how each was obtained; S5, paired results of every change of information source; S6, every number quoted in the manuscript with its source table.

## Abbreviations

AUPRC: area under the precision–recall curve; AUROC: area under the receiver operating characteristic curve; GEO: Gene Expression Omnibus; KD: knockdown; TF: transcription factor; ULM: univariate linear model.

## Declarations

**Ethics approval and consent to participate.** Not applicable. This study reanalyses publicly available data and involves no new experiments on humans or animals.

**Consent for publication.** Not applicable.

**Availability of data and materials.** Code, environment files, patches, result tables, plot data and figure scripts are available at `https://github.com/kokitsuyuzaki/rba-experiments2`. The analysed data are public: the Zhu benchmark code and data (`https://github.com/zhuzhe0011/Benchmarking-Methods-for-Inferring-Single-cell-Transcription-Factor-Activity`, commit b904196, and PerturBase, `http://www.perturbase.cn/`); the CollecTRI benchmark data and network (Zenodo records 7035528 and 8192729); the Holland comparison (Zenodo record 3564179); the DoRothEA benchmark (Zenodo record 2646279); the decoupleR benchmark (Zenodo record 5645208); ChEA3 libraries (`https://maayanlab.cloud/chea3/`); the TFActProfiler network (`https://github.com/HikaruSugimoto/tfactprofiler`); and the genome-scale Perturb-seq pseudobulk profiles (figshare, `https://doi.org/10.25452/figshare.plus.20029387`). Raw data and per-cell matrices are not redistributed.

**Competing interests.** K.T. is a co-author of the TFActProfiler study [@sugimoto2026], one of the eight audited studies. It was audited with the same rules as the others, and results are reported with and without it. K.T. declares no other competing interests.

**Funding.** This work was supported by JSPS KAKENHI (grant numbers 23K11312, 24K02011 and 24K21269) and JST A-STEP (grant number JPMJTR25UJ). Neither funder had any role in the design of the study, in the collection, analysis or interpretation of the data, or in writing the manuscript.

**Authors' contributions.** K.T. is the sole author. K.T. conceived and designed the study, performed the audit and all analyses, prepared the figures and tables, and wrote the manuscript. K.T. read and approved the final manuscript.

**Acknowledgements.** The author thanks the Data Science Core, and in particular Tomoyuki Nezu, for providing the AWS computing environment used for this study.

**Use of generative AI and AI-assisted technologies.** Claude Code (Claude Opus 5.5, Anthropic) was used as a coding agent to implement the reproductions, analyses, figures and tables and to draft the manuscript, under the author's direction. A separate language model (Claude Sonnet) independently checked the bibliographic records and the statements attributed to each cited work. No AI system is an author. The author is responsible for the content.
