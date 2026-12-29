# Figure legends

Each legend is the caption of the figure of the same number in `manuscript/build/figures/en/`. The plotted numbers are written by `scripts/manuscript/figures.py` to `results/plot_data/ms_fig<N>*.tsv`. Studies are named by first author or by the resource they introduced (Table 1); colours identify studies and are the same in every figure.

---

## Figure 1

**Figure 1 | Methods and resources against the own-mRNA baseline under each study's conditions.** Each panel is one study and uses that study's main metric, written under its name. Each point is one method or resource compared in the study: the x coordinate is the own-mRNA baseline and the y coordinate the method, evaluated on the same experiments, cells and candidate TFs. Filled circles mark the methods or resources promoted by the study (Table 2); points below the diagonal score lower than the baseline. The baseline's value differs between points of one panel when methods score different experiment–TF pairs: in the Zhu benchmark each method is paired with the baseline on the perturbations it could score, and in the DoRothEA study each confidence level covers different TFs. The Holland comparison shows the three datasets together (axes from 0.4), the TFActProfiler study the two cell lines, the decoupleR study all 17 statistics, and the ChEA3 study the six single libraries and two integrated rankings. For the ChEA3 study the baseline was recomputed from the original samples ({{s06_n}} human experiments), because ChEA3 receives gene sets.

---

## Figure 2

**Figure 2 | Difference between the promoted method and the own-mRNA baseline in each study.** Points are differences, method minus baseline, in the study's main metric (calibrated AUPRC for the TFActProfiler study, pooled AUROC for the CollecTRI study); for the Zhu benchmark, "pairwise" uses the perturbations metaTF could score and "common set" the {{s01_common_n}} perturbations all eight methods could score; lines are 95% intervals from paired resampling of source studies (Zhu benchmark, CollecTRI, ChEA3, DoRothEA and decoupleR studies) or perturbed genes (Holland comparison, metaTF and TFActProfiler studies). Negative values mean that the baseline scored higher. Values are written on the right. For the metaTF study (mean AUROC over TFs), the asterisk marks published metaTF values computed on the authors' cell set, which differs from the reconstructed cells on which the baseline was computed; DoRothEA was recomputed on the same cells as the baseline. Metrics differ between studies, so rows of different studies are not comparable in size. For the ChEA3 study the first row uses a baseline built from the gene set itself and the second a baseline recomputed from the original samples.

---

## Figure 3

**Figure 3 | Selection on the TF's own change and self-edges.** **(a)** AUROC of the method or resource (filled circles, solid lines) and of the own-mRNA baseline (open circles, dashed lines) under the authors' selection of experiments, with the selection removed, and, for the CollecTRI study, on the excluded experiments only. CollecTRI values are medians over negative down-samplings; the others are pooled AUROC. **(b)** TFActProfiler benchmark: pooled AUROC of TFActProfiler and CollecTRI with ULM, with and without self-edges, in RPE1 (solid) and K562 (dotted) cells. The grey band spans the baseline in the same experiments.

---

## Figure 4

**Figure 4 | Networks fitted on the evaluation cells.** **(a)** Zhu benchmark, authors' outputs: AUROC gain of metaTF with its added network over its prior-only form, against the perturbed-cell composition (the perturbation's share of the dataset's cells; log scale), for {{c_merge_n}} perturbations. Spearman's ρ with a 95% interval from resampling source studies. **(b)** The same correlation for every fitting method, each against a network-free comparator (prior-only metaTF for metaTF; ULM with CollecTRI otherwise). **(c)** TP53 knockdown in doxorubicin-treated cells: cell AUROC of metaTF fitted on 420 of the 617 cells, and of the fixed prior network, separately on cells used and not used in fitting. One dataset and one random draw; no correlation is computed for two levels.

---

## Figure 5

**Figure 5 | The own-mRNA baseline in further published benchmarks.** Each panel uses one study's main metric; the x coordinate is the own-mRNA baseline and the y coordinate the method promoted by the study, on the same evaluation units; the grey line marks equality. Panels a, b, e and f use metrics where higher is better, so points above the line favour the method; panels c and d use ranks, where points below the line favour the method. **(a)** Cell-line-specific regulons (M2Kb), MC-AUPRC in K562, MCF7 and HepG2 cells. **(b)** GEDI, mean per-TF cell AUROC in the two batch directions, for TFs with strong responses in the training batch. **(c)** TIGER, mean rank of the knocked-down TF in A375 and MCF7 cells. **(d)** Rank of the silenced regulator per experiment for VIPER (published ranks; the baseline rank is rescaled to the original number of regulators) and for RegEnrich (full score; this method already contains an own-expression term); log scale. **(e)** Yeast, median rank percentile of the perturbed TF for the recommended network, deletions and induction. **(f)** Benchmarks in which the methods receive gene lists (BART, ChIP-Atlas and Lisa in the Lu benchmark, MRR@100; TRAPT, MRR with unmeasured candidates placed above the true TF); the baseline uses the full statistic, so these are not direct comparisons. Intervals and the classification of each comparison are given in Table 3 and Supplementary Table S5.

