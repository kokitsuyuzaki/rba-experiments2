# Route-C restriction for metaTF Merge (01's methord/metatf/metaTF_Merge.R, same calls and parameters).
# arm=all : official (PIDC on all evaluation cells)      -> should reproduce the author output
# arm=ctrl: PIDC GRN inferred on control cells only; prior, integraNets, filterRegulons(on control-cell GRN) unchanged;
#           VIPER activity then computed on ALL cells with the resulting regulons.
# Note: official code calls regulonActivity(gene_list = merge_regulons), so filterRegulons output is unused there too.
# arm=cells: PIDC on an explicit list of fit cells given in CTRL_CELLS_TXT (overlap-swap design).
# arm=randS: PIDC on a random subset of all cells with the same size as the control set (seed S): sample-size control.
# Usage: Rscript metatf_merge_crestrict.R EXPR_CSV GO_TF_CSV PRIOR_RDS CTRL_CELLS_TXT ARM OUTPREFIX [NCORES]
args <- commandArgs(trailingOnly = TRUE)
expr_csv <- args[1]; tf_csv <- args[2]; prior_rds <- args[3]; ctrl_txt <- args[4]; arm <- args[5]; out <- args[6]
N <- if (length(args) >= 7) as.integer(args[7]) else 12
suppressMessages({library(dplyr); library(PIDC); library(scATFR); library(S4Vectors); library(SummarizedExperiment); library(SingleCellExperiment)})
exp_data <- read.csv(expr_csv, header = TRUE, row.names = 1, check.names = FALSE) %>% as.matrix()
TFs <- read.csv(tf_csv, header = T, stringsAsFactors = F)$TF
fit_data <- exp_data
if (arm == "ctrl") {
  ctrl <- readLines(ctrl_txt)
  # Express CSV orientation: check whether cells are columns or rows
  if (sum(colnames(exp_data) %in% ctrl) > 0) fit_data <- exp_data[, colnames(exp_data) %in% ctrl, drop = FALSE] else fit_data <- exp_data[rownames(exp_data) %in% ctrl, , drop = FALSE]
  message("fit cells: ", if (sum(colnames(exp_data) %in% ctrl) > 0) ncol(fit_data) else nrow(fit_data))
}
if (grepl("^rand", arm)) {  # size-matched random subset of ALL cells (seed from arm name, e.g. rand3): sample-size control
  ctrl <- readLines(ctrl_txt); set.seed(as.integer(sub("rand", "", arm)))
  bycol <- sum(colnames(exp_data) %in% ctrl) > 0
  k <- if (bycol) sum(colnames(exp_data) %in% ctrl) else sum(rownames(exp_data) %in% ctrl)
  fit_data <- if (bycol) exp_data[, sample(ncol(exp_data), k), drop = FALSE] else exp_data[sample(nrow(exp_data), k), , drop = FALSE]
}
if (arm == "cells") {  # explicit fit-cell list (overlap-swap design, r01_overlap_swap_v1): CTRL_CELLS_TXT holds the fit cells
  keep <- readLines(ctrl_txt); stopifnot(all(keep %in% colnames(exp_data)))
  fit_data <- exp_data[, colnames(exp_data) %in% keep, drop = FALSE]; message("fit cells: ", ncol(fit_data))
}
fit <- scATFR(exp_data = fit_data)
fit <- inferGRNs(x = fit, method = "pidc", ncores = N)
if (any(is.na(metadata(fit)$scATFR$GRNs$pidc))) {
  metadata(fit)$scATFR$GRNs$pidc@listData <- lapply(metadata(fit)$scATFR$GRNs$pidc@listData, function(x) { if (is.numeric(x)) { x[is.nan(x)] <- 0; x[is.na(x)] <- 0 }; x })
}
pidc_net <- PIDC::matToNet(weightMat = as.matrix(GRN(x = fit, i = "pidc")), methods = "aracne") %>% filter(regulator %in% TFs)
colnames(pidc_net) <- c("tf", "target", "weight")
net <- readRDS(prior_rds) %>% filter(tf %in% TFs)
merge <- integraNets(grnNets = list(pidc_net, net), join_type = "full", norm_weight = FALSE, return_sig = T, min_target_num = 10, max_target_num = 2000, ncores = 1, maxInter = 5)
merge_regulons <- dfToList(merge)
fit <- filterRegulons(x = fit, gene_list = merge_regulons, use_grn = "pidc")  # kept for fidelity; official code then passes gene_list=merge_regulons, so this result is not used
atfr <- if (arm != "all") scATFR(exp_data = exp_data) else fit
atfr <- regulonActivity(x = atfr, gene_list = merge_regulons, method = "viper", ncores = N)
write.csv(assay(altExp(atfr, "viper")), file = paste0(out, "_act.csv"), row.names = TRUE)
write.csv(merge %>% filter(weight != 0), file = paste0(out, "_net.csv"), row.names = TRUE)
