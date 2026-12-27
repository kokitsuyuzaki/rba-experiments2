# 03 Holland 2020 Fig 3a: recompute AUROC from distributed per-contrast scores (Zenodo 3564179 output.zip, in_vitro_benchmark/ss_analysis/*_contrast_sub.rds)
# Positive = regulon of the perturbed TF in its own contrast; score sign flipped (knockdown/CRISPRi -> lower activity expected).
# Filtering mirrors the official Rmd (see inline comment).
# AUROC computed with pROC-free Mann-Whitney formula (ties averaged). Compared with *_performance_result_sub.rds ("individual" rows).
suppressMessages(library(tidyverse))
D <- "/data/rba2/raw/p03/output_zenodo/in_vitro_benchmark"
common <- readRDS(file.path(D, "meta/common_tfs_perttarget_scenic_dorothea_gtex.rds"))$tf
bad <- readRDS(file.path(D, "expr/bad_experiments.rds"))$contrast   # QC: CRISPRi target logFC > 0 (12/141)
auroc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
files <- c(DoRothEA = "ss_viper", `D-AUCell` = "aucell_dorothea", metaVIPER = "ss_metaviper", SCENIC = "scenic")
perf_files <- c(DoRothEA = "ss_viper", `D-AUCell` = "aucell", metaVIPER = "ss_metaviper", SCENIC = "scenic")
out <- list()
for (m in names(files)) {
  x <- readRDS(file.path(D, "ss_analysis", paste0(files[m], "_contrast_sub.rds")))
  col <- names(x)[sapply(x, is.list)][1]
  pr <- readRDS(file.path(D, "ss_analysis", paste0(perf_files[m], "_performance_result_sub.rds"))) %>% filter(metric == "roc_auc", type == "individual")
  if ("confidence" %in% names(pr)) pr <- pr %>% filter(confidence == "ABCDE")
  for (i in seq_len(nrow(x))) {
    cl <- as.character(x$class[i]); d <- x[[col]][[i]]
    # mirrors analyses/in_vitro_benchmark.Rmd (official, commit d8e7707): anti_join bad experiments; drop FOXA2/PITX2 regulons;
    # keep regulons of TFs targeted in the dataset (semi_join perturbed_tfs). *_contrast_sub.rds is already restricted to shared TFs.
    d <- d %>% filter(!contrast %in% bad, !tf %in% c("FOXA2", "PITX2"))
    d <- d %>% filter(tf %in% unique(d$target))
    if ("confidence" %in% names(d)) d <- d   # all confidence levels (ABCDE)
    y <- d$tf == d$target
    rep_auc <- pr$auc[as.character(pr$class) == cl]
    out[[length(out) + 1]] <- tibble(method = m, class = cl, n_pos = sum(y), n_neg = sum(!y), coverage = n_distinct(d$tf[y]),
                                     auroc_recomputed = auroc(-d[[3]], y), auroc_distributed = if (length(rep_auc)) rep_auc[1] else NA_real_)
  }
}
R <- bind_rows(out); print(R, n = 50)
write_tsv(R, "/home/ubuntu/rba-experiments2/results/tables/p03_fig3a_reaggregate.tsv")

# ---- Robustness of Fig 3a claims (additional_condition): cluster bootstrap over perturbed TFs (all contrasts of a resampled TF,
# positive and negative rows where target == TF, are kept together), B = 2000, paired across methods (same resampled TFs).
set.seed(2000)
get_d <- function(m, cl) {
  x <- readRDS(file.path(D, "ss_analysis", paste0(files[m], "_contrast_sub.rds"))); col <- names(x)[sapply(x, is.list)][1]
  d <- x[[col]][[which(as.character(x$class) == cl)]] %>% filter(!contrast %in% bad, !tf %in% c("FOXA2", "PITX2"))
  d %>% filter(tf %in% unique(d$target)) %>% transmute(tf, target, contrast, score = -.data[[names(d)[3]]], method = m)
}
boot <- list()
for (cl in c("perturbseq_7", "perturbseq_13", "crispri")) {
  A <- bind_rows(lapply(names(files), get_d, cl = cl)); tfs <- sort(unique(A$target))
  obs <- A %>% group_by(method) %>% summarise(auc = auroc(score, tf == target))
  bs <- replicate(2000, {
    s <- sample(tfs, length(tfs), replace = TRUE)
    B <- bind_rows(lapply(seq_along(s), function(k) A %>% filter(target == s[k]) %>% mutate(cl_id = k)))
    sapply(names(files), function(m) { b <- B %>% filter(method == m); y <- b$tf == b$target; if (sum(y) == 0 || sum(!y) == 0) NA else auroc(b$score, y) })
  })
  pairs <- combn(names(files), 2)
  for (j in seq_len(ncol(pairs))) {
    a <- pairs[1, j]; b <- pairs[2, j]; dd <- bs[a, ] - bs[b, ]
    boot[[length(boot) + 1]] <- tibble(class = cl, n_tf = length(tfs), method_1 = a, method_2 = b,
      diff_obs = obs$auc[obs$method == a] - obs$auc[obs$method == b], ci_lo = quantile(dd, .025, na.rm = TRUE), ci_hi = quantile(dd, .975, na.rm = TRUE),
      p_m1_gt_m2 = mean(dd > 0, na.rm = TRUE), best_freq_m1 = mean(apply(bs, 2, function(v) names(which.max(v))) == a, na.rm = TRUE))
  }
}
BT <- bind_rows(boot); print(BT, n = 30, width = 200)
write_tsv(BT, "/home/ubuntu/rba-experiments2/results/tables/p03_fig3a_bootstrap.tsv")
