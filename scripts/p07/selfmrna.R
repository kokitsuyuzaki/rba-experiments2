# 07 DoRothEA benchmark B1: "TF own-mRNA" baseline (run_type additional_condition; run r07_selfmrna_v1).
#
# Question: under the authors' B1 conditions (same 130 experiments, same TF x experiment candidate rows, same official
# evaluator lib_accuracy.r::activities2accuracy), does DoRothEA level X beat a score built from the candidate TF's own gene
# in the same contrast?
#
# Pre-declared definition (single variant, fixed before looking at results):
#   - Input = the limma contrast tables distributed in Zenodo 2646279 (data/regulons_QC/B1_perturbations/contrasts/<exp>.rdata),
#     i.e. the same tables that DEs2activities() (code/lib/functions.r:274-309) fed to msVIPER. Processing copied from there:
#     drop Symbol "" / NA, keep the first row per Symbol (topTable order = smallest P first),
#     z = qnorm(P/2, lower.tail = FALSE) * sign(logFC). (Checked: msviper on this signature reproduces distributed NES exactly.)
#   - own-mRNA score for row (TF, experiment) = z[TF] in that experiment, multiplied by -1 exactly as NES is multiplied by -1 in
#     code/regulons_QC/3_format_results/B1_singleGEOper.r (df$NES = df$NES * -1). Exact symbol match only; no alias rescue.
#     TF genes absent from the contrast table are NA (unmeasured/unmappable), never 0; those rows are excluded from the paired
#     comparison and counted in the coverage columns.
#   - The score uses only (TF, experiment); labels are not read. Verified by permuting perturbed_TF across experiments.
# Evaluation:
#   - as_coded (primary): official activities2accuracy (PRROC scores.class0 = non-perturbed rows = foreground), balanced by
#     100 down-samplings, seeds 1-5 averaged; AUROC via pROC (direction auto; identical for either foreground).
#   - intended (sensitivity): same, but get_aucPR uses perturbed rows as foreground with score -y.
# Uncertainty: study-cluster (GEO id) paired bootstrap, B = 2000, seed 20261228; within each replicate the same down-sampling
#   indices are applied to both methods (paired); 100 down-samplings; AUROC by a rank implementation that matches pROC
#   direction = "auto" and a copy of the PRROC auc.integral formula (both checked equal to pROC / PRROC in-script). Percentile 95% interval of DoRothEA - own-mRNA.
# Usage: nice -n 15 Rscript selfmrna.R OUTDIR [B=2000] [NCORES=4]
args <- commandArgs(TRUE); out <- args[1]
B <- if (length(args) > 1) as.integer(args[2]) else 2000L
NC <- if (length(args) > 2) as.integer(args[3]) else 4L
dir.create(out, showWarnings = FALSE, recursive = TRUE)
suppressMessages({library(plyr); library(PRROC); library(pROC); library(dplyr); library(parallel)})
src <- "/data/rba2/src/p07_tfbenchmark/code/regulons_QC/4_plot_accuracy/lib_accuracy.r"
code <- readLines(src); code <- code[!grepl("^require\\(ROCR\\)", code)]
eval(parse(text = code))
get_aucPR_as_coded <- get_aucPR
get_aucPR_intended <- function(observed, expected)
  pr.curve(scores.class0 = -observed[expected == 1], scores.class1 = -observed[expected == 0])$auc.integral
BDIR <- "/data/rba2/raw/p07/data/regulons_QC/B1_perturbations"
load(file.path(BDIR, "results/aggregated_activities_formated.rdata"))   # df
df <- subset(df, regulon_evidence == "omnipath_scores" & regulon_dataset %in% LETTERS[1:5])
df <- df[, c("regulon_dataset", "experiment", "TF", "perturbed_TF", "is_TF_perturbed", "perturbation_GEOid",
             "perturbation_treatment", "NES")]
cat("experiments", length(unique(df$experiment)), "studies", length(unique(df$perturbation_GEOid)), "\n")

# ---- own-mRNA score (label-free) ----
sig_cache <- new.env()
get_sig <- function(e) {
  if (!is.null(sig_cache[[e]])) return(sig_cache[[e]])
  D <- get(load(file.path(BDIR, "contrasts", paste0(e, ".rdata"))))
  D <- subset(D, Symbol != ""); D <- subset(D, !duplicated(Symbol))
  z <- (qnorm(D$P.Value / 2, lower.tail = FALSE) * sign(D$logFC)); names(z) <- as.character(D$Symbol)
  sig_cache[[e]] <- z; z
}
build_own <- function(d) {           # d: any data frame with TF, experiment; only these two columns are read
  v <- rep(NA_real_, nrow(d))
  for (e in unique(d$experiment)) { i <- which(d$experiment == e); z <- get_sig(e); v[i] <- -1 * unname(z[d$TF[i]]) }
  v
}
df$own <- build_own(df)
set.seed(7); dperm <- df; pm <- sample(unique(df$experiment)); mp <- setNames(pm, unique(df$experiment))
ptf <- tapply(df$perturbed_TF, df$experiment, `[`, 1)
dperm$perturbed_TF <- unname(ptf[mp[dperm$experiment]]); dperm$is_TF_perturbed <- dperm$TF == dperm$perturbed_TF
perm_ok <- identical(build_own(dperm), df$own) && any(dperm$is_TF_perturbed != df$is_TF_perturbed)
cat("label permutation leaves own-mRNA scores unchanged:", perm_ok, "\n"); stopifnot(perm_ok)

# ---- subsets ----
key <- paste(df$TF, df$experiment)
lev_keys <- lapply(LETTERS[1:5], function(L) key[df$regulon_dataset == L])
all_keys <- Reduce(intersect, lev_keys)
subsets <- list()
for (L in LETTERS[1:5]) subsets[[paste0("level_", L)]] <- list(rows = df[df$regulon_dataset == L, ], levels = L)
ALL <- df[key %in% all_keys, ]
subsets[["all_level_intersection"]] <- list(rows = ALL, levels = LETTERS[1:5])

# long frame for the official evaluator: one regulon_dataset value per (subset, method, row-set)
long <- list(); cov <- list()
for (s in names(subsets)) {
  R <- subsets[[s]]$rows
  for (L in subsets[[s]]$levels) {
    r <- R[R$regulon_dataset == L, ]
    r_full <- r; r_com <- r[!is.na(r$own), ]
    cov[[paste(s, L)]] <- data.frame(subset = s, level = L, rows_total = nrow(r_full), rows_own_measured = nrow(r_com),
      pos_total = sum(r_full$is_TF_perturbed), pos_own_measured = sum(r_com$is_TF_perturbed),
      exp_total = length(unique(r_full$experiment)), exp_common = length(unique(r_com$experiment)),
      studies_common = length(unique(r_com$perturbation_GEOid)), tf_common = length(unique(r_com$TF)),
      perturbedTF_common = length(unique(r_com$TF[r_com$is_TF_perturbed])),
      pos_exp_common = length(unique(r_com$experiment[r_com$is_TF_perturbed])))
    if (s != "all_level_intersection")
      long[[length(long) + 1]] <- data.frame(regulon_dataset = paste(s, "full", paste0("DoRothEA_", L), sep = "|"),
                                             regulon_evidence = "x", TF = r_full$TF, NES = r_full$NES, is_TF_perturbed = r_full$is_TF_perturbed)
    long[[length(long) + 1]] <- data.frame(regulon_dataset = paste(s, "common", paste0("DoRothEA_", L), sep = "|"),
                                           regulon_evidence = "x", TF = r_com$TF, NES = r_com$NES, is_TF_perturbed = r_com$is_TF_perturbed)
  }
  rc <- R[R$regulon_dataset == subsets[[s]]$levels[1] & !is.na(R$own), ]
  long[[length(long) + 1]] <- data.frame(regulon_dataset = paste(s, "common", "own_mRNA", sep = "|"),
                                         regulon_evidence = "x", TF = rc$TF, NES = rc$own, is_TF_perturbed = rc$is_TF_perturbed)
}
LONG <- do.call(rbind, long); COV <- do.call(rbind, cov)
write.table(COV, file.path(out, "coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(COV)
# experiment-level coverage of the perturbed TF's own gene
pe <- unique(df[df$is_TF_perturbed, c("experiment", "perturbed_TF")])
ex_all <- unique(df[, c("experiment", "perturbed_TF", "perturbation_GEOid", "perturbation_treatment")])
ex_all$own_z_perturbedTF <- -build_own(data.frame(TF = ex_all$perturbed_TF, experiment = ex_all$experiment))
write.table(ex_all, file.path(out, "experiments_own_z.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("perturbed TF own gene measured in", sum(!is.na(ex_all$own_z_perturbedTF)), "/", nrow(ex_all), "experiments\n")

# ---- point estimates: official evaluator, seeds 1-5 ----
res <- list()
if (Sys.getenv("SKIP_POINT") != "1") for (s in 1:5) for (dirn in c("as_coded", "intended")) {
  get_aucPR <- if (dirn == "as_coded") get_aucPR_as_coded else get_aucPR_intended
  assign("get_aucPR", get_aucPR, envir = globalenv())
  set.seed(s); a <- activities2accuracy(LONG, balanced_accuracy = FALSE, performance_method = "aucPR")
  a$seed <- s; a$metric <- "AUPRC"; a$direction <- dirn; res[[length(res) + 1]] <- a
  if (dirn == "as_coded") { set.seed(s); r <- suppressMessages(activities2accuracy(LONG, balanced_accuracy = FALSE, performance_method = "aucROC"))
    r$seed <- s; r$metric <- "AUROC"; r$direction <- "direction_free"; res[[length(res) + 1]] <- r }
}
assign("get_aucPR", get_aucPR_as_coded, envir = globalenv())
P <- if (length(res)) do.call(rbind, res) else data.frame()
write.table(P, file.path(out, "point_seeds.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- paired study-cluster bootstrap ----
auroc_auto <- function(x, y) {      # y 1 = case (perturbed). pROC direction auto: '<' if median(controls) <= median(cases)
  r <- rank(x); n1 <- sum(y == 1); n0 <- sum(y == 0)
  a <- (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  if (median(x[y == 0]) <= median(x[y == 1])) a else 1 - a
}
# PRROC auc.integral without the Davis-Goadrich extra (copied formula of PRROC:::compute.pr, unweighted); checked equal below
pr_int <- function(fg, bg) {
  s <- c(fg, bg); w <- c(rep(1, length(fg)), rep(0, length(bg)))
  o <- order(s, decreasing = TRUE); s <- s[o]; w <- w[o]
  tp <- cumsum(w); fp <- cumsum(1 - w); u <- c(s[-length(s)] != s[-1], TRUE); tp <- tp[u]; fp <- fp[u]
  r <- length(fg); tpp <- c(0, tp[-length(tp)]); fpp <- c(0, fp[-length(fp)])
  h <- (fp - fpp) / (tp - tpp); a <- 1 + h; b <- (fpp - h * tpp) / r
  z <- tp == tpp; h[z] <- 1; a[z] <- 1; b[z] <- 0
  v <- (tp / r - tpp / r - b / a * (log(a * tp / r + b) - log(a * tpp / r + b))) / a
  v2 <- (tp / r - tpp / r) / a; v[b == 0] <- v2[b == 0]; sum(v)
}
aucPR_as_coded_fast <- function(o, yy) pr_int(o[yy == 0], o[yy == 1])
aucPR_intended_fast <- function(o, yy) pr_int(-o[yy == 1], -o[yy == 0])
set.seed(11); for (k in 1:200) { x <- c(rnorm(30), rnorm(30, sample(c(-1, 1), 1))); if (k %% 2 == 0) x <- round(x, 1); y <- rep(0:1, each = 30)
  stopifnot(abs(auroc_auto(x, y) - roc(predictor = x, response = y, quiet = TRUE)$auc[1]) < 1e-12)
  stopifnot(abs(aucPR_as_coded_fast(x, y) - get_aucPR_as_coded(x, y)) < 1e-12, abs(aucPR_intended_fast(x, y) - get_aucPR_intended(x, y)) < 1e-12) }
cat("fast AUROC / PR-integral implementations match pROC / PRROC on 200 test cases\n")
boot_sets <- list(level_A = list(s = "level_A", L = "A"), level_B = list(s = "level_B", L = "B"),
                  all_level_intersection = list(s = "all_level_intersection", L = c("A", "B", "E")))
NDS <- 100
set.seed(20261228)
studies_all <- sort(unique(df$perturbation_GEOid))
draws <- lapply(seq_len(B), function(b) sample(studies_all, length(studies_all), replace = TRUE))
boot_out <- list()
for (bs in names(boot_sets)) {
  R <- subsets[[boot_sets[[bs]]$s]]$rows; R <- R[!is.na(R$own), ]
  W <- R[R$regulon_dataset == boot_sets[[bs]]$L[1], c("TF", "experiment", "perturbation_GEOid", "is_TF_perturbed", "own")]
  for (L in boot_sets[[bs]]$L) W[[paste0("D_", L)]] <- R$NES[R$regulon_dataset == L][match(paste(W$TF, W$experiment), paste(R$TF, R$experiment)[R$regulon_dataset == L])]
  stopifnot(!anyNA(W))
  meths <- c(paste0("D_", boot_sets[[bs]]$L), "own")
  idx_by_study <- split(seq_len(nrow(W)), W$perturbation_GEOid)
  one <- function(b) {
    set.seed(20261228 + b)
    ii <- unlist(idx_by_study[draws[[b]]], use.names = FALSE)
    y <- W$is_TF_perturbed[ii] + 0; pos <- which(y == 1); neg <- which(y == 0); n <- min(length(pos), length(neg))
    if (n < 2) return(NULL)
    acc <- matrix(0, length(meths), 3, dimnames = list(meths, c("AUPRC_as_coded", "AUPRC_intended", "AUROC")))
    for (k in 1:NDS) {
      pp <- pos[sample.int(length(pos), n)]; nn <- neg[sample.int(length(neg), n)]
      yy <- c(rep(0, n), rep(1, n))
      for (m in meths) { o <- W[[m]][ii][c(nn, pp)]
        acc[m, 1] <- acc[m, 1] + aucPR_as_coded_fast(o, yy); acc[m, 2] <- acc[m, 2] + aucPR_intended_fast(o, yy)
        acc[m, 3] <- acc[m, 3] + auroc_auto(o, yy) }
    }
    acc <- acc / NDS
    data.frame(b = b, method = rep(meths, 3), metric = rep(colnames(acc), each = length(meths)), value = as.vector(acc), npos = length(pos))
  }
  t0 <- Sys.time()
  bo <- do.call(rbind, mclapply(seq_len(B), one, mc.cores = NC))
  cat(bs, "bootstrap done in", format(Sys.time() - t0), "\n")
  bo$boot_set <- bs; boot_out[[bs]] <- bo
}
BO <- do.call(rbind, boot_out)
write.table(BO, gzfile(file.path(out, "bootstrap_replicates.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(COV = COV, P = P, BO = BO, B = B, NDS = NDS), file.path(out, "selfmrna_results.rds"))

# ---- summary table ----
if (nrow(P)) {
  sp <- do.call(rbind, strsplit(P$regulon_dataset, "|", fixed = TRUE))
  P$subset <- sp[, 1]; P$row_set <- sp[, 2]; P$method <- sp[, 3]
  S <- P %>% group_by(subset, row_set, method, metric, direction) %>%
    summarise(estimate = mean(AUC), seed_sd = sd(AUC), n_seeds = n(), n_perturbed_TFs = coverage[1], .groups = "drop") %>% as.data.frame()
  # denominators from the evaluated rows
  den <- do.call(rbind, lapply(split(LONG, LONG$regulon_dataset), function(x) {
    k <- strsplit(x$regulon_dataset[1], "|", fixed = TRUE)[[1]]
    data.frame(subset = k[1], row_set = k[2], method = k[3], n_rows = nrow(x), n_pos = sum(x$is_TF_perturbed), n_neg = sum(!x$is_TF_perturbed), n_TFs = length(unique(x$TF)))
  }))
  S <- merge(S, den, by = c("subset", "row_set", "method"))
  S$level <- ifelse(S$method == "own_mRNA", NA, sub("DoRothEA_", "", S$method))
  cv <- COV; cv$key <- paste(cv$subset, cv$level)
  lv1 <- ifelse(S$subset == "all_level_intersection", "A", sub("level_", "", S$subset))
  m <- match(paste(S$subset, ifelse(is.na(S$level), lv1, S$level)), cv$key)
  S$n_experiments <- cv$exp_common[m]; S$n_studies <- cv$studies_common[m]
  S$level_rows_total <- cv$rows_total[m]; S$level_rows_own_measured <- cv$rows_own_measured[m]
  S$own_coverage_rows <- S$level_rows_own_measured / S$level_rows_total
  S$own_coverage_positives <- cv$pos_own_measured[m] / cv$pos_total[m]
  own <- S[S$method == "own_mRNA", c("subset", "metric", "direction", "estimate")]; names(own)[4] <- "own_estimate"
  S <- merge(S, own, by = c("subset", "metric", "direction"), all.x = TRUE)
  S$diff_vs_own <- ifelse(S$row_set == "common" & S$method != "own_mRNA", S$estimate - S$own_estimate, NA)
  # bootstrap intervals
  BO$metric2 <- ifelse(BO$metric == "AUROC", "AUROC", "AUPRC")
  BO$direction <- c(AUPRC_as_coded = "as_coded", AUPRC_intended = "intended", AUROC = "direction_free")[BO$metric]
  bw <- reshape(BO[, c("boot_set", "b", "method", "metric2", "direction", "value")], idvar = c("boot_set", "b", "metric2", "direction"),
                timevar = "method", direction = "wide")
  bi <- list()
  for (bs in unique(bw$boot_set)) for (L in boot_sets[[bs]]$L) {
    x <- bw[bw$boot_set == bs, ]; d <- x[[paste0("value.D_", L)]] - x$value.own
    for (g in split(seq_along(d), paste(x$metric2, x$direction))) {
      dd <- d[g]; dd <- dd[!is.na(dd)]
      bi[[length(bi) + 1]] <- data.frame(subset = bs, method = paste0("DoRothEA_", L), metric = x$metric2[g[1]], direction = x$direction[g[1]],
        boot_mean_diff = mean(dd), ci_lo = unname(quantile(dd, 0.025)), ci_hi = unname(quantile(dd, 0.975)), boot_prop_diff_gt0 = mean(dd > 0),
        B_used = length(dd))
    }
  }
  BI <- do.call(rbind, bi); BI$row_set <- "common"
  S <- merge(S, BI, by = c("subset", "row_set", "method", "metric", "direction"), all.x = TRUE)
  S$B <- ifelse(is.na(S$B_used), NA, B); S$boot_unit <- ifelse(is.na(S$B_used), NA, "GEO study (perturbation_GEOid), paired, 100 down-samplings")
  S$paper_id <- "07"; S$benchmark <- "B1"; S$run_type <- "additional_condition"; S$run_id <- "r07_selfmrna_v1"
  S$note <- ifelse(S$row_set == "full", "DoRothEA on all level rows (reference; own-mRNA not required)",
            ifelse(S$method == "own_mRNA", "own-mRNA = -1 * limma z of candidate TF gene (same contrast as NES)", "DoRothEA on rows where own-mRNA is measured"))
  cols <- c("paper_id", "benchmark", "subset", "row_set", "method", "metric", "direction", "estimate", "seed_sd", "n_seeds",
            "n_experiments", "n_studies", "n_TFs", "n_perturbed_TFs", "n_rows", "n_pos", "n_neg", "level_rows_total", "level_rows_own_measured",
            "own_coverage_rows", "own_coverage_positives", "own_estimate", "diff_vs_own", "boot_mean_diff", "ci_lo", "ci_hi", "boot_prop_diff_gt0",
            "B", "B_used", "boot_unit", "run_type", "run_id", "note")
  S <- S[order(S$subset, S$row_set, S$metric, S$direction, S$method), cols]
  num <- sapply(S, is.numeric); S[num] <- lapply(S[num], function(v) signif(v, 6))
  write.table(S, file.path(out, "p07_selfmrna.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  print(S[S$row_set == "common" & S$direction != "intended", c("subset", "method", "metric", "direction", "estimate", "diff_vs_own", "ci_lo", "ci_hi")])
}
writeLines(format(Sys.time()), file.path(out, "DONE"))
cat("DONE\n")
