# RegEnrich own-DE term (PD of Eq. 6) for all 9 experiments of Tao et al. 2022 Table 1, without the network.
# Pre-processing / design / contrast mirror paodan/RegEnrich_CustomCode@5baa860 (scripts 6_evaluateOnGeneKnockDown_*_v0.99.14.R);
# PD from RegEnrich::regenrich_diffExpr (limma). Candidates = RegEnrich default regulators (unique TFs$TF_name) present after
# pre-processing (a superset of the regulators that enter the original ranking, which also requires the network).
# Output: one table per experiment with gene, p, logFC (all genes) -> ranks computed in regenrich_tables.py.
suppressMessages({library(RegEnrich); library(limma); library(BiocParallel)})
outdir <- commandArgs(trailingOnly = TRUE)[1]
raw <- "/data/rba2/raw/r4"
readSM <- function(f) as.matrix(read.delim(gzfile(f), comment.char = "!", check.names = FALSE, row.names = 1))
readMeta <- function(f) {
  l <- readLines(gzfile(f)); l <- l[grepl("^!Sample_", l)]
  sp <- lapply(strsplit(l, "\t"), function(v) gsub('^"|"$', "", v))
  list(keys = sapply(sp, `[`, 1), vals = lapply(sp, `[`, -1))
}
readGPL <- function(f) {
  gl <- readLines(f); gl <- gl[(grep("^ID\t", gl)[1]):(grep("^!platform_table_end", gl) - 1)]
  read.delim(text = gl, check.names = FALSE, colClasses = "character", quote = "")
}
collapse <- function(X, geneName, split) {  # original: drop "", first token by split, first probe per symbol
  geneName[is.na(geneName)] <- ""
  X <- X[geneName != "", , drop = FALSE]
  g1 <- strsplit2(geneName[geneName != ""], split = split)[, 1]
  keep <- !duplicated(g1); X <- X[keep, ]; rownames(X) <- g1[keep]; X
}
data(TFs); regulators <- unique(TFs$TF_name)
bpparam <- register(SerialParam())
de <- function(expr, pheno, design, contrast, tag) {
  obj <- RegenrichSet(expr = expr, colData = pheno, method = "limma", minMeanExpr = -20, design = design, contrast = contrast,
                      reg = regulators, BPPARAM = bpparam, networkConstruction = "COEN", enrichTest = "FET")
  obj <- regenrich_diffExpr(obj)
  d <- as.data.frame(mcols(obj))
  write.table(d, file.path(outdir, paste0("ownDE_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(tag, nrow(d), "genes;", sum(regulators %in% d[, 1]), "default regulators measured\n")
}
gpl8300 <- readGPL(file.path(raw, "regenrich/gpl_full/GPL8300_full.txt"))
gpl6947 <- readGPL(file.path(raw, "regenrich/gpl_full2/GPL6947_full.txt"))
gpl570 <- readGPL(file.path(raw, "regenrich/gpl_full2/GPL570_full.txt"))

# GSE17172 (FOXM1; MYB additional): MAS5 samples, scale()
X <- readSM(file.path(raw, "c015/geo_matrix/GSE17172_series_matrix.txt.gz"))[, paste0("GSM4295", 57:65)]
X <- scale(collapse(X, gpl8300[match(rownames(X), gpl8300$ID), "Gene Symbol"], " /// "))
ph <- data.frame(row.names = colnames(X), group = factor(rep(c("Fox", "MYB", "NT"), each = 3), levels = c("NT", "Fox", "MYB")))
dz <- model.matrix(~1 + group, data = ph)
de(X, ph, dz, c(0, 1, 0), "GSE17172_ST486_FOXM1"); de(X, ph, dz, c(0, 0, 1), "GSE17172_ST486_MYB_additional")

# GSE2350 (BCL6, Ramos): last 8 samples, log10, scale()
X <- readSM(file.path(raw, "c015/geo_matrix/GSE2350-GPL8300_series_matrix.txt.gz")); X <- log10(X[, tail(colnames(X), 8)])
X <- scale(collapse(X, gpl8300[match(rownames(X), gpl8300$ID), "Gene Symbol"], " /// "))
ph <- data.frame(row.names = colnames(X), group = factor(rep(c("NT", "BCL6"), each = 4), levels = c("NT", "BCL6")))
de(X, ph, model.matrix(~group, data = ph), c(0, 1), "GSE2350_Ramos_BCL6")

# GSE51978 (CHAF1A, IMR32): log10, split "/", no scale
X <- log10(readSM(file.path(raw, "c015/geo_matrix/GSE51978_series_matrix.txt.gz")))
X <- collapse(X, gpl570[match(rownames(X), gpl570$ID), "Gene Symbol"], "/")
ph <- data.frame(row.names = colnames(X), group = factor(rep(c("D00", "D05", "D10"), each = 3), levels = c("D00", "D05", "D10")))
dz <- model.matrix(~group, data = ph)
de(X, ph, dz, c(0, 1, 0), "GSE51978_IMR32_CHAF1A_day5"); de(X, ph, dz, c(0, 0, 1), "GSE51978_IMR32_CHAF1A_day10")

# GSE19114: BTIC (second batch) and last 12 samples (third batch, SNB19); ILMN_Gene split "/", no scale
f <- file.path(raw, "c015/geo_matrix/GSE19114_series_matrix.txt.gz")
X0 <- readSM(f); m <- readMeta(f)
acc <- m$vals[[which(m$keys == "!Sample_geo_accession")]]
ch <- m$vals[which(m$keys == "!Sample_characteristics_ch1")]
cell <- sub("^cell type/line: ", "", ch[[1]]); trans <- sub("^transduction: ", "", ch[[2]])
kd <- apply(strsplit2(trans, " ")[, c(1, 6)], 1, paste0, collapse = "_")
grp <- gsub("NON-TARGET", "NT", toupper(sub("_$", "", kd)))
names(cell) <- names(grp) <- acc
for (b in c("BTIC", "SNB19_third")) {
  ids <- if (b == "BTIC") acc[cell == "BTIC"] else tail(colnames(X0), 12)
  X <- X0[, ids]
  X <- collapse(X, gpl6947[match(rownames(X), gpl6947$ID), "ILMN_Gene"], "/")
  ph <- data.frame(row.names = ids, group = factor(grp[ids], levels = c("NT", "STAT3", "CEBPB", "STAT3_CEBPB")))
  print(table(ph$group))
  dz <- model.matrix(~0 + group, data = ph)
  for (nm in c("STAT3", "CEBPB", "STAT3_CEBPB")) {
    ct <- c(-1, 0, 0, 0); ct[match(nm, levels(ph$group))] <- 1
    de(X, ph, dz, ct, paste0("GSE19114_", b, "_", nm))
  }
}
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo_ownDE.txt"))
