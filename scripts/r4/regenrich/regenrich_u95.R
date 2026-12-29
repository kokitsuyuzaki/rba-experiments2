# RegEnrich recomputation for the two HG-U95Av2 experiments of Tao et al. 2022 Table 1 (GSE17172 FOXM1, GSE2350 BCL6).
# Mirrors paodan/RegEnrich_CustomCode@5baa860 6_evaluateOnGeneKnockDown_{GSE17172_ref17,GSE2350}_v0.99.14.R
# (pre-processing, design, contrast, RegenrichSet parameters, seeds). Differences (env): local series matrix + GPL8300 full table
# instead of getGEO(); RegEnrich 1.0.1 instead of 0.99.14. Additional condition: GSE17172 NT vs MYB on the same network.
# Output: full results_score() tables (reg, negLogPDEA, negLogPEnrich, logFC, score) for FET and GSEA.
suppressMessages({library(RegEnrich); library(limma); library(BiocParallel)})
args <- commandArgs(trailingOnly = TRUE); outdir <- args[1]; which <- args[2]
raw <- "/data/rba2/raw/r4"
gl <- readLines(file.path(raw, "regenrich/gpl_full/GPL8300_full.txt"))
gl <- gl[(grep("^ID\t", gl)[1]):(grep("^!platform_table_end", gl) - 1)]
gplTab <- read.delim(text = gl, check.names = FALSE, colClasses = "character", quote = "")
stopifnot(nrow(gplTab) == 12625)
readSM <- function(f) {
  x <- read.delim(gzfile(f), comment.char = "!", check.names = FALSE, row.names = 1)
  as.matrix(x)
}
prep <- function(X) {  # as in the original: drop empty symbols, first symbol before " /// ", first probe per symbol, scale()
  geneName <- gplTab[match(rownames(X), gplTab$ID), "Gene Symbol"]
  geneName[is.na(geneName)] <- ""
  X <- X[geneName != "", ]
  g1 <- strsplit2(geneName[geneName != ""], split = " /// ")[, 1]
  keep <- !duplicated(g1)
  X <- X[keep, ]; rownames(X) <- g1[keep]
  scale(X)
}
data(TFs); regulators <- unique(TFs$TF_name)
bpparam <- register(MulticoreParam(2))
run <- function(expr, pheno, design, contrasts, tag, softPower = NULL, RsquaredCut = NULL) {
  args <- list(expr = expr, colData = pheno, method = "limma", minMeanExpr = -20, design = design,
               contrast = contrasts[[1]], reg = regulators, BPPARAM = bpparam, networkConstruction = "COEN",
               softPower = softPower, maxSize = 15000, enrichTest = "FET")
  if (!is.null(RsquaredCut)) args$RsquaredCut <- RsquaredCut
  object <- do.call(RegenrichSet, args)
  t0 <- Sys.time()
  object <- object %>% regenrich_diffExpr() %>% regenrich_network()
  net <- results_topNet(object)
  cat(tag, "network done", format(Sys.time() - t0), "genes", nrow(object), "\n")
  for (nm in names(contrasts)) {
    object <- object %>% regenrich_diffExpr(contrast = contrasts[[nm]])
    regenrich_network(object) <- net
    object <- object %>% regenrich_enrich(enrichTest = "FET") %>% regenrich_rankScore()
    write.table(as.data.frame(results_score(object)), file.path(outdir, paste0(tag, "_", nm, "_FET.tsv")), sep = "\t", quote = FALSE)
    set.seed(1234)
    object <- object %>% regenrich_enrich(enrichTest = "GSEA", nperm = 10000) %>% regenrich_rankScore()
    write.table(as.data.frame(results_score(object)), file.path(outdir, paste0(tag, "_", nm, "_GSEA.tsv")), sep = "\t", quote = FALSE)
    de <- as.data.frame(mcols(object)); write.table(de, file.path(outdir, paste0(tag, "_", nm, "_DE.tsv")), sep = "\t", quote = FALSE)
    cat(tag, nm, "done", format(Sys.time() - t0), "\n")
  }
}
if (which == "GSE17172") {
  X <- readSM(file.path(raw, "c015/geo_matrix/GSE17172_series_matrix.txt.gz"))
  ids <- c(paste0("GSM4295", 57:65))  # MAS5 samples: Fox1-3, MYB1-3, NT1-3
  X <- X[, ids]
  pheno <- data.frame(row.names = ids, group = factor(rep(c("Fox", "MYB", "NT"), each = 3), levels = c("NT", "Fox", "MYB")))
  design <- model.matrix(~1 + group, data = pheno)
  run(prep(X), pheno, design, list(FOXM1 = c(0, 1, 0), MYB_additional = c(0, 0, 1)), "GSE17172")
}
if (which == "GSE2350") {
  X <- readSM(file.path(raw, "c015/geo_matrix/GSE2350-GPL8300_series_matrix.txt.gz"))
  ids <- tail(colnames(X), 8)
  stopifnot(identical(ids, paste0("GSM4762", 21:28)))
  X <- log10(X[, ids])
  pheno <- data.frame(row.names = ids, group = factor(rep(c("NT", "BCL6"), each = 4), levels = c("NT", "BCL6")))
  design <- model.matrix(~group, data = pheno)
  run(prep(X), pheno, design, list(BCL6 = c(0, 1)), "GSE2350", RsquaredCut = 0.8)
}
writeLines(capture.output(sessionInfo()), file.path(outdir, paste0("sessionInfo_", which, ".txt")))
