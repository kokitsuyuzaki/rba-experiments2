# GEDI (Madrigal 2024) Supp Fig 11 reproduction, training side (R1) + signatures for R2.
# env: rba3-r (scran 1.34.0, scuttle 1.16.0; used read-only). run_id r4_gedi_v1.
# Data: Holland/03 Zenodo 3564179 Genga CRISPRi matrix (5,281 cells x 12,781 genes), as stated in GEDI SI 2.1.7.
suppressMessages({library(scran); library(scuttle); library(SingleCellExperiment); library(Matrix)})
D <- "/data/rba2/raw/p03/data_zenodo/in_vitro_benchmark/crispri"; RUN <- "/data/rba2/runs/r4_gedi_v1"
e <- new.env(); load(file.path(D, "count_matrix.RData"), e); X <- get(ls(e)[1], e)
g <- new.env(); load(file.path(D, "guide_matrix.RData"), g); G <- get(ls(g)[1], g)
b <- new.env(); load(file.path(D, "batch_matrix.RData"), b); B <- get(ls(b)[1], b)
guide <- colnames(G)[max.col(G)]; tf <- sub("-gRNA.*", "", guide); batch <- colnames(B)[max.col(B)]
meta <- data.frame(cell = rownames(X), guide = guide, tf = tf, batch = batch, stringsAsFactors = FALSE)
write.table(meta, file.path(RUN, "cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
sce <- SingleCellExperiment(list(counts = Matrix(t(X), sparse = TRUE)))
sce <- logNormCounts(sce)                                   # whole dataset (SI 2.1.7)
writeMM(logcounts(sce), file.path(RUN, "logcounts_all.mtx"))
writeLines(rownames(sce), file.path(RUN, "genes.txt")); writeLines(colnames(sce), file.path(RUN, "cells.txt"))
tfs <- setdiff(sort(unique(tf)), "Scramble")
set.seed(20261228)
pv <- list(); sig <- list(); tfcounts <- list()
for (tb in c("1", "2")) {
  idx <- which(batch == tb)
  s <- sce[, idx]
  s_b <- logNormCounts(sce[, idx])                           # normalised within the training batch (variant)
  lc_all <- as.matrix(logcounts(s)); lc_b <- as.matrix(logcounts(s_b))
  dec <- modelGeneVar(s_b); hvg <- getTopHVGs(dec, n = 2000)
  rv_all <- apply(lc_all, 1, var); top500_all <- names(sort(rv_all, decreasing = TRUE))[1:500]
  rv_b <- apply(lc_b, 1, var); top500_b <- names(sort(rv_b, decreasing = TRUE))[1:500]
  pc <- function(M, scale = FALSE) prcomp(t(M), center = TRUE, scale. = scale, rank. = 40)$x
  variants <- list(   # (i) mirrors scater::runPCA defaults (ntop = 500 by variance, centred, not scaled)
    i_top500var_wholenorm = function() pc(lc_all[top500_all, ]),
    ii_top500var_batchnorm = function() pc(lc_b[top500_b, ]),
    iii_hvg2000_center = function() pc(lc_b[hvg, ]),
    iv_hvg2000_scale = function() pc(lc_b[hvg, ], TRUE),
    v_all_center_irlba = function() irlba::prcomp_irlba(t(lc_all), n = 40, center = TRUE, scale. = FALSE)$x)
  for (vn in names(variants)) {
    message(Sys.time(), " batch ", tb, " variant ", vn); PC <- variants[[vn]]()
    for (t in tfs) {
      y <- as.integer(tf[idx] == t)
      if (sum(y) == 0) next
      f1 <- suppressWarnings(glm(y ~ PC, family = binomial)); f0 <- glm(y ~ 1, family = binomial)
      lr <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0)))
      pv[[length(pv) + 1]] <- data.frame(train_batch = tb, variant = vn, tf = t, n_pert_train = sum(y),
                                         lr = lr, p = pchisq(lr, df = ncol(PC), lower.tail = FALSE))
    }
  }
  # signatures: scoreMarkers, perturbed (TF t) vs all other cells of the training batch; mean standardized Cohen's d
  message(Sys.time(), " scoreMarkers batch ", tb)
  for (t in tfs) {
    y <- ifelse(tf[idx] == t, "pert", "other")
    tfcounts[[length(tfcounts) + 1]] <- data.frame(train_batch = tb, tf = t, n_pert = sum(y == "pert"), n_other = sum(y == "other"))
    if (sum(y == "pert") < 2) next
    sm <- scoreMarkers(s, groups = y)                        # logcounts of whole-dataset normalisation
    p <- sm[["pert"]]
    sig[[length(sig) + 1]] <- data.frame(train_batch = tb, tf = t, gene = rownames(p), cohen = p$mean.logFC.cohen,
                                         logFC_detected = p$mean.logFC.detected, self_gene = rownames(p) == t)
  }
}
write.table(do.call(rbind, pv), file.path(RUN, "train_lrt_pvalues.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, sig), file.path(RUN, "train_signatures.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, tfcounts), file.path(RUN, "train_tf_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(RUN, "sessionInfo_train.txt"))
