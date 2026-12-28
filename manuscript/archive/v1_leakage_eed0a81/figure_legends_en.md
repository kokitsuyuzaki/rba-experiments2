# Figure legends

Each legend is the caption of the figure of the same number in `manuscript/build/figures/en/`. The plotted numbers are written by `scripts/manuscript/figures.py` to `results/plot_data/ms_fig<N>*.tsv`. Studies are named by first author or by the resource they introduced (Table 1); colours identify studies and are the same in every figure.

---

## Figure 1

**Figure 1 | Three routes of data leakage into a TF activity benchmark, and how well the audited benchmarks were reproduced.** **(a)** A perturbation benchmark scores whether a method gives the experimentally perturbed TF (TF X) the most extreme activity. Dashed arrows show the three leakage routes by which information about the evaluation can reach the method's regulatory knowledge: the evaluated experiment itself is used as evidence (1, same-experiment leakage), other experiments on the same TF are used (2, same-TF leakage), or the network is fitted on the evaluation cells or samples (3). The related shortcut through the TF's own mRNA and self-edges was examined separately. **(b)** Each point is one value reported in an original paper (x) and the value obtained in this study (y); colour gives the study (as in **c**) and the marker how the value was obtained. The diagonal marks perfect agreement. Only values on a 0–1 scale are shown. **(c)** Number of values compared per study, by agreement with the reported value. The metaTF and TFActProfiler studies are absent because their published figures were not reproduced.

---

## Figure 2

**Figure 2 | Exposure to data leakage for each study, method and leakage route.** Each row is one method (or a group of methods with an identical record) in one study and one leakage route, shown by colour. A bar spans the identification interval of the fraction of evaluation units exposed to leakage: its left end counts only units with confirmed leakage and its right end adds units whose status is unknown. A filled circle means leakage was confirmed for every unit; an open circle means leakage was impossible or refuted for every unit. N is the number of evaluation units. Rows in which a de novo network method in the Zhu benchmark could not use prior knowledge at all are omitted; the full record is Supplementary Table S1.

---

## Figure 3

**Figure 3 | Reported performance by leakage through fitting on the evaluation cells.** **(a, b)** Zhu benchmark: mean cell AUROC of each method on the perturbations it can score (**a**) and on the {{p01_n_common}} perturbations all eight methods can score (**b**). Filled circles, network or weights fitted on the evaluation cells (leakage confirmed); open circles, fixed network (leakage impossible). Spearman's ρ is descriptive, because only one method is free of this leakage. **(c)** Holland comparison: AUROC pooled over contrasts for each tool on three datasets. The horizontal line marks chance (0.5). No line connects the two groups, because no intermediate level of fitting was measured.

---

## Figure 4

**Figure 4 | Removing one source of leakage within a method.** **(a)** Zhu benchmark, authors' outputs: AUROC of metaTF with a prior network only (x) and with a network inferred from the evaluation cells added (y), for the {{pm_n_pairs}} perturbations scored by both; points above the diagonal favour the added network. **(b)** metaTF on TP53 in the Dox dataset, with the network fitted on all cells as published, on control cells only, or on the same number of randomly drawn cells; activity is scored on all cells in each case. One perturbation and one random draw, so no interval can be given. **(c)** Removal of leakage sources on fixed evaluation units: edges whose only evidence is the evaluation studies (first row), and design choices made on the benchmark data (other rows). Δ is performance under the original condition minus performance after the change. Lines are 95% intervals from resampling source studies (first row) or the 2.5–97.5 percentiles over {{p02_sign_S}} random halvings of the evaluation studies (other rows). Accuracy measures differ between rows and are written on the right; rows are not comparable with one another.

---

## Figure 5

**Figure 5 | Restricting comparisons to evaluation units every method can score.** **(a)** Zhu benchmark: number of perturbations scorable by every method in a subset of k methods; the line is the median over all subsets of size k and the band the range. **(b)** Zhu benchmark: mean cell AUROC of each method on its own scorable perturbations and on the {{p01_n_common}} perturbations all eight methods can score; numbers are ranks. **(c)** Fraction of evaluation units kept in the common set, with counts, in the Zhu benchmark, the CollecTRI study and the Holland comparison. Units are perturbations, experiments or perturbed TFs, as labelled.

---

## Figure 6

**Figure 6 | The shortcut through the perturbed TF's own mRNA and self-edges.** **(a)** Zhu benchmark: mean cell AUROC of each method minus that of scoring cells by the perturbed TF's own mRNA, on the same perturbations, with 95% intervals from resampling source studies. Grey, authors' outputs; colour, scoring added in this study with ULM and the CollecTRI or TFActProfiler network. Perturbations were selected on the TF's own mRNA, which favours the baseline. **(b)** AUROC with self-edges minus AUROC without them. Each label gives the evaluation data, then the network. Rows on the Zhu data use the mean cell AUROC with resampling of datasets or source studies; rows on the TFActProfiler study's knockdown data use AUROC pooled over experiments with resampling of perturbed TFs. Lines are 95% intervals.
