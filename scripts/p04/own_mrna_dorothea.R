# 04 (Hu 2025, metaTF) Fig. 2a / Table S2: per-TF AUROC on the reconstructed GSE127202 CRISPRi cell set.
# run_id r04_ownmrna_v1. Arms:
#   own_mRNA   (additional_condition): score = scater::logNormCounts logcounts of the perturbed TF's own gene. Built from the
#              expression matrix only (no labels). Present in the matrix -> measured (zeros are measured zeros); absent -> NA.
#   DoRothEA   (independent_reimpl of Rmd section 6 "dornthea flow"): viper(method="scale", minsize=4,
#              eset.filter=FALSE) on logcounts with dorothea_hs (all confidence levels) restricted to TFs in col_data$TF.
#              Regulon source: dorothea 1.22.0 (authors' version unknown) and, as sensitivity, the copy shipped in scATFR
#              (data/dorothea_regulons.rda, hs_regulons).
# Metric exactly as the Rmd: for TF i, cells = Scramble + cells whose guide targets i; label Scramble = 1, KO = -1;
# ROCR::prediction(score, label) -> AUC (positive class = Scramble; i.e. AUROC = P(score_ctrl > score_KO), ties averaged).
# Cell sets: primary (Table S1 diff guides of the 40 Table S2 TFs + Scramble), secondary (all >=10-cell guides of the 40 TFs).
# Genes with zero counts in the union of both sets are dropped before normalisation (avoids NaN rows in viper "scale";
# does not change library sizes). Guide features stay in the matrix as in the Rmd.
suppressMessages({library(Matrix); library(SingleCellExperiment); library(viper); library(ROCR); library(dplyr)})
RUN0 <- "/data/rba2/runs/r04_cellset_v1"; RUN <- "/data/rba2/runs/r04_ownmrna_v1"
M <- readMM(file.path(RUN0, "counts_union.mtx")); M <- as(M, "CsparseMatrix")
rownames(M) <- readLines(file.path(RUN0, "genes_union.tsv")); colnames(M) <- readLines(file.path(RUN0, "cells_union.tsv"))
meta <- read.delim(file.path(RUN0, "cells.tsv")); rownames(meta) <- meta$cell
meta$TF <- ifelse(meta$is_ctrl == "True" | meta$is_ctrl == TRUE, "Scramble", meta$tf)
s2 <- read.delim(text = system("/data/conda/envs/rba2-dcp/bin/python -c \"import pandas as pd;pd.read_excel('/data/rba2/raw/literature/04/ADVS-12-e10745-s007.xlsx',header=3).to_csv('/dev/stdout',sep='\\t',index=False)\"", intern = TRUE))
tf40 <- s2$TFs
doro <- list(dorothea_1.22.0 = read.delim(file.path(RUN, "dorothea_hs_1.22.0.tsv")))
load("/data/rba2/src/p04_metatf/data/dorothea_regulons.rda"); doro$scATFR_shipped <- dorothea_regulons$hs_regulons
df2reg <- function(d) lapply(split(d, d$tf), function(x) list(tfmode = setNames(x$mor, x$target), likelihood = rep(1, nrow(x))))

auc_rocr <- function(score, lab) { p <- ROCR::prediction(score, ifelse(lab == "Scramble", 1, -1)); ROCR::performance(p, "auc")@y.values[[1]] }
out <- list(); cov <- list()
for (set in c("primary", "secondary")) {
  keep <- meta$cell[meta[[set]] %in% c(TRUE, "True")]
  cd <- meta[keep, ]; X <- M[, keep]
  sce <- SingleCellExperiment(list(counts = X), colData = cd)
  sce <- scater::logNormCounts(sce)
  L <- as.matrix(logcounts(sce))
  tfs_eval <- intersect(tf40, unique(cd$TF))
  acts <- list()
  for (src in names(doro)) {
    r <- doro[[src]] %>% filter(tf %in% cd$TF)
    acts[[src]] <- viper(L, df2reg(r), method = "scale", minsize = 4, eset.filter = FALSE, cores = 1, verbose = FALSE)
  }
  for (tf in tf40) {
    cells_i <- rownames(cd)[cd$TF %in% c(tf, "Scramble")]; lab <- cd[cells_i, "TF"]
    n_ko <- sum(lab == tf)
    own_status <- if (!tf %in% rownames(L)) "unmeasured" else "measured"
    own <- if (own_status == "measured" && n_ko > 0) auc_rocr(L[tf, cells_i], lab) else NA_real_
    zko <- if (own_status == "measured" && n_ko > 0) mean(L[tf, cells_i[lab == tf]] == 0) else NA_real_
    zct <- if (own_status == "measured") mean(L[tf, cells_i[lab == "Scramble"]] == 0) else NA_real_
    row <- data.frame(cell_set = set, tf = tf, n_ko_cells = n_ko, n_ctrl_cells = sum(lab == "Scramble"),
                      n_ko_guides = length(unique(cd[cells_i[lab == tf], "guide"])), own_status = own_status,
                      own_frac_zero_ko = zko, own_frac_zero_ctrl = zct, auroc_own_mRNA = own)
    for (src in names(doro)) {
      a <- acts[[src]]
      row[[paste0("auroc_DoRothEA_", src)]] <- if (tf %in% rownames(a) && n_ko > 0) auc_rocr(a[tf, cells_i], lab) else NA_real_
      row[[paste0("doro_targets_", src)]] <- sum(doro[[src]]$tf == tf)
    }
    out[[length(out) + 1]] <- row
  }
}
res <- bind_rows(out) %>% left_join(s2 %>% rename(tf = TFs, reported_metaTF = metaTF, reported_SCENIC = SCENIC, reported_DoRothEA = DoRothEA), by = "tf")
write.table(res, "/home/ubuntu/rba-experiments2/results/tables/p04_per_tf_auroc.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(capture.output(sessionInfo())), file.path(RUN, "sessionInfo.txt"))
print(res %>% group_by(cell_set) %>% summarise(n = sum(!is.na(auroc_own_mRNA)), own = mean(auroc_own_mRNA, na.rm = TRUE),
      doro = mean(auroc_DoRothEA_dorothea_1.22.0, na.rm = TRUE), doro_ship = mean(auroc_DoRothEA_scATFR_shipped, na.rm = TRUE),
      rep_doro = mean(reported_DoRothEA, na.rm = TRUE), rep_meta = mean(reported_metaTF)))
file.create(file.path(RUN, "DONE"))
