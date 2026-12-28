# 03 Holland 2020 Fig 3a: TF own-mRNA baseline (run_type additional_condition, run_id r03_selfmrna_v1).
#
# Pre-declared definition (single variant, fixed before computing; no alternatives were tried):
#   score_own(t, c) = -logFC(gene t, contrast c), where logFC is the limma lmFit + contrasts.fit coefficient
#   (perturbed-group mean - control-group mean of scran log-normalised expression) distributed by the authors in
#   output/in_vitro_benchmark/expr/limma_result.rds (built by analyses/in_vitro_benchmark.Rmd, commit d8e7707).
#   The methods' contrast scores are the same estimator applied to per-cell activity matrices (tidy()$estimate),
#   and the authors orient them as predictor = -estimate (knockout/CRISPRi -> lower activity). Same orientation here.
#   Gene mapping: exact symbol match of candidate TF to limma `gene`. Not present -> unmeasured (NA); more than one row per
#   (gene, contrast) -> ambiguous (NA). logFC exactly 0 is kept as a measured value and further classified as
#   "constant" (all-zero in both groups' cells) or "measured_zero" using norm_expr.rds. Missing values are never set to 0.
#   The score matrix is built from (candidate TF, contrast) only; the perturbed-target label is used only for evaluation.
#
# Evaluation universe = Fig. 3a (official Rmd): drop QC-bad contrasts (CRISPRi target logFC >= 0, 12/141), drop FOXA2/PITX2,
# candidate TFs = TFs shared by all 4 resources (common_tfs_...rds) that are perturbed in the dataset; positive = tf == target;
# pooled AUROC (Mann-Whitney, ties averaged), per dataset. Secondary, declared before computing: CRISPRi without the QC
# exclusion (the QC uses the target's own logFC, i.e. the own-mRNA score of the positive rows).
# Bootstrap: clusters = perturbed target TF (all contrasts of a resampled target kept together), B = 2000, paired across
# arms, seed 20261228.
suppressMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
D <- "/data/rba2/raw/p03/output_zenodo/in_vitro_benchmark"
RUN <- "/data/rba2/runs/r03_selfmrna_v1"
OUT <- "/home/ubuntu/rba-experiments2/results/tables/p03_selfmrna.tsv"
dir.create(RUN, showWarnings = FALSE, recursive = TRUE)
B <- 2000; SEED <- 20261228

auroc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

common <- readRDS(file.path(D, "meta/common_tfs_perttarget_scenic_dorothea_gtex.rds"))$tf
bad <- readRDS(file.path(D, "expr/bad_experiments.rds"))$contrast
files <- c(DoRothEA = "ss_viper", `D-AUCell` = "aucell_dorothea", metaVIPER = "ss_metaviper", SCENIC = "scenic")
reported <- c(`perturbseq_7:DoRothEA` = 0.752, `perturbseq_7:D-AUCell` = 0.629, `perturbseq_7:SCENIC` = 0.631, `perturbseq_7:metaVIPER` = 0.533,
              `crispri:D-AUCell` = 0.626, `crispri:DoRothEA` = 0.608)   # exact values in the text; others only in Fig. 3a
limma <- readRDS(file.path(D, "expr/limma_result.rds"))

# ---- method scores (distributed), unfiltered except shared-TF restriction already in *_sub
meth <- function(m, cl) {
  x <- readRDS(file.path(D, "ss_analysis", paste0(files[m], "_contrast_sub.rds"))); col <- names(x)[sapply(x, is.list)][1]
  d <- x[[col]][[which(as.character(x$class) == cl)]]
  d %>% transmute(tf, contrast, score = -.data[[names(d)[3]]]) %>% mutate(arm = m)
}

# ---- own-mRNA score matrix: label-free (needs only candidate TF list and contrast list)
build_own <- function(lr, cand, contrasts) {
  g <- lr %>% filter(gene %in% cand, contrast %in% contrasts) %>% count(gene, contrast, name = "nrow") %>%
    left_join(lr %>% filter(gene %in% cand, contrast %in% contrasts) %>% group_by(gene, contrast) %>%
                summarise(logFC = if (n() == 1) logFC[1] else NA_real_, .groups = "drop"), by = c("gene", "contrast"))
  expand_grid(tf = cand, contrast = contrasts) %>%
    left_join(g, by = c("tf" = "gene", "contrast")) %>%
    mutate(status = case_when(!tf %in% lr$gene ~ "unmeasured", is.na(nrow) ~ "unmeasured",
                              nrow > 1 ~ "ambiguous", logFC == 0 ~ "zero", TRUE ~ "measured"),
           score = if_else(status %in% c("measured", "zero"), -logFC, NA_real_)) %>%
    select(tf, contrast, logFC, status, score)
}

norm <- NULL; design <- readRDS(file.path(D, "meta/design_df.rds"))
classify_zero <- function(own, cl) {     # distinguish constant (all zero in both groups) from measured zero
  z <- own %>% filter(status == "zero"); if (!nrow(z)) return(own)
  if (is.null(norm)) norm <<- readRDS(file.path(D, "expr/norm_expr.rds"))
  X <- norm$norm_expr[[which(as.character(norm$class) == cl)]]; dm <- design$design[[which(as.character(design$class) == cl)]]
  ctrl <- grep("^control", colnames(dm), value = TRUE)
  lab <- sapply(seq_len(nrow(z)), function(i) {
    p <- strsplit(z$contrast[i], "_")[[1]]
    grp <- if (cl == "crispri") paste0(p[1], "_", p[2]) else paste0("p_sg", p[1], "_", p[2], "_", p[3])
    cells <- rownames(dm)[dm[, grp] == 1 | dm[, ctrl] == 1]
    if (all(X[z$tf[i], cells] == 0)) "constant" else "measured_zero"
  })
  own$status[own$status == "zero"] <- lab; own
}

boot_idx <- function(target, tfs, B) {   # list of row-index vectors per bootstrap replicate
  rows <- split(seq_along(target), factor(target, levels = tfs))
  lapply(seq_len(B), function(b) unlist(rows[sample(tfs, length(tfs), replace = TRUE)], use.names = FALSE))
}

results <- list(); coverage <- list(); allscores <- list(); perm <- list()
set.seed(SEED)
for (an in c("perturbseq_7", "perturbseq_13", "crispri", "crispri_noQC")) {
  cl <- sub("_noQC", "", an); qc <- !grepl("noQC", an)
  lr <- limma$limma_result[[which(as.character(limma$class) == cl)]]
  M <- bind_rows(lapply(names(files), meth, cl = cl))
  targets_all <- lr %>% distinct(contrast, target)                 # target label (evaluation only)
  contrasts <- targets_all$contrast; if (qc) contrasts <- setdiff(contrasts, bad)
  perturbed <- unique(targets_all$target[targets_all$contrast %in% contrasts])  # perturbed TFs after QC (as official Rmd)
  cand <- sort(setdiff(intersect(common, perturbed), c("FOXA2", "PITX2")))
  own <- classify_zero(build_own(lr, cand, contrasts), cl) %>% mutate(arm = "own_mRNA")
  # label-permutation check: permuting contrast->target labels leaves the score matrix unchanged
  tp <- targets_all %>% mutate(target = sample(target))
  lr_p <- lr %>% select(-target) %>% left_join(tp, by = "contrast")   # limma table with permuted target labels
  own_p <- build_own(lr_p, cand, contrasts)
  perm[[an]] <- tibble(analysis = an, score_matrix_identical = identical(own_p$score, own$score[match(paste(own_p$tf, own_p$contrast), paste(own$tf, own$contrast))]),
                       auroc_true = NA_real_, auroc_permuted_labels = NA_real_)
  Mf <- M %>% filter(contrast %in% contrasts, tf %in% cand)
  A <- bind_rows(Mf, own %>% select(tf, contrast, score, arm)) %>% left_join(targets_all, by = "contrast") %>% mutate(y = tf == target)
  allscores[[an]] <- A %>% mutate(analysis = an)
  ok <- A %>% filter(arm == "own_mRNA", !is.na(score))
  perm[[an]]$auroc_true <- auroc(ok$score, ok$y)
  okp <- ok %>% select(-target) %>% left_join(tp, by = "contrast"); perm[[an]]$auroc_permuted_labels <- auroc(okp$score, okp$tf == okp$target)
  coverage[[an]] <- own %>% left_join(targets_all, by = "contrast") %>% mutate(pos = tf == target) %>%
    group_by(status, pos) %>% summarise(n_rows = n(), n_tf = n_distinct(tf), .groups = "drop") %>% mutate(analysis = an)

  arms <- c(names(files), "own_mRNA"); W <- A %>% select(tf, contrast, target, y, arm, score) %>% pivot_wider(names_from = arm, values_from = score)
  stopifnot(!any(duplicated(W[c("tf", "contrast")])))
  tfs <- sort(unique(W$target)); bi <- boot_idx(W$target, tfs, B)
  subsets <- list(own_coverage = !is.na(W$own_mRNA), all_methods = complete.cases(W[arms]))
  for (m in names(files)) subsets[[paste0("pair_", m)]] <- !is.na(W$own_mRNA) & !is.na(W[[m]])
  # bootstrap: the same resampled target clusters (row indices of W) are used for every subset and arm (paired)
  for (sn in names(subsets)) {
    s <- subsets[[sn]]; w <- W[s, ]
    arm_set <- if (sn == "own_coverage") arms else if (sn == "all_methods") arms else c(sub("pair_", "", sn), "own_mRNA")
    obs <- sapply(arm_set, function(a) auroc(w[[a]], w$y))
    S <- as.matrix(W[arm_set]); yy <- W$y
    bs <- sapply(bi, function(ix) { j <- ix[s[ix]]; yj <- yy[j]
      if (sum(yj) == 0 || sum(!yj) == 0) rep(NA_real_, length(arm_set)) else apply(S[j, , drop = FALSE], 2, auroc, y = yj) })
    bs <- matrix(bs, nrow = length(arm_set), dimnames = list(arm_set, NULL))
    rk_wo <- rank(-obs[setdiff(arm_set, "own_mRNA")], ties.method = "min"); rk_w <- rank(-obs, ties.method = "min")
    for (a in arm_set) {
      dd <- if (a == "own_mRNA") rep(NA_real_, B) else bs[a, ] - bs["own_mRNA", ]
      rep_d <- allscores[[an]] %>% filter(arm == a)  # reproduced value on the authors' full Fig. 3a rows
      results[[length(results) + 1]] <- tibble(
        analysis = an, class = cl, subset = sn, arm = a,
        reported = if (qc && a != "own_mRNA") unname(reported[paste0(cl, ":", a)]) else NA_real_,
        reproduced_fig3a = if (a != "own_mRNA") auroc(rep_d$score, rep_d$y) else NA_real_,
        auroc = unname(obs[a]), own_mRNA_auroc = unname(obs["own_mRNA"]),
        diff_vs_own = if (a == "own_mRNA") NA_real_ else unname(obs[a] - obs["own_mRNA"]),
        ci_lo = if (a == "own_mRNA") NA_real_ else unname(quantile(dd, .025, na.rm = TRUE)),
        ci_hi = if (a == "own_mRNA") NA_real_ else unname(quantile(dd, .975, na.rm = TRUE)),
        p_boot_gt_own = if (a == "own_mRNA") NA_real_ else mean(dd > 0, na.rm = TRUE),
        n_boot_valid = sum(!is.na(bs[a, ])),
        n_pos = sum(w$y), n_neg = sum(!w$y), n_tf_pos = n_distinct(w$tf[w$y]), n_target_clusters = length(tfs),
        own_rows_scored = sum(!is.na(W$own_mRNA)), rows_total = nrow(W),
        rank_without_own = if (a == "own_mRNA") NA_integer_ else as.integer(rk_wo[a]), rank_with_own = as.integer(rk_w[a]),
        run_type = "additional_condition", run_id = "r03_selfmrna_v1")
    }
  }
}
R <- bind_rows(results) %>% mutate(across(where(is.double), ~ signif(.x, 6)))
write_tsv(R, OUT)
write_tsv(bind_rows(coverage), file.path(RUN, "coverage.tsv"))
write_tsv(bind_rows(perm), file.path(RUN, "label_permutation_check.tsv"))
write_tsv(bind_rows(allscores) %>% select(analysis, arm, tf, contrast, target, y, score), file.path(RUN, "scores_long.tsv.gz"))
writeLines(capture.output(sessionInfo()), file.path(RUN, "sessionInfo.txt"))
print(bind_rows(coverage), n = 50); print(bind_rows(perm))
stopifnot(all(abs(R$reproduced_fig3a - R$reported) < 6e-4, na.rm = TRUE))   # Fig. 3a reproduction check
print(R %>% filter(subset == "own_coverage") %>% select(analysis, arm, reported, reproduced_fig3a, auroc, diff_vs_own, ci_lo, ci_hi, n_pos, n_neg, n_tf_pos, rank_without_own, rank_with_own), n = 40, width = 200)
file.create(file.path(RUN, "DONE"))
