# Export the deposited author outputs (TIGER_fit.rds Z, VIPER.rds, CMF *TFAiteration19.csv) as candidate x unit TSVs.
# Usage: Rscript 02_export_deposited.R <zenodo_root> <outdir>
args <- commandArgs(TRUE); zroot <- args[1]; out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (cl in c("A375", "MCF7")) {
  units <- readLines(file.path(out, "..", "methods", sprintf("%s_units.txt", cl)))
  k <- length(units)
  tg <- readRDS(file.path(zroot, sprintf("result/%s/TIGER_fit.rds", cl)))
  Z <- tg$Z
  vp <- readRDS(file.path(zroot, sprintf("result/%s/VIPER.rds", cl)))
  cmf <- as.matrix(read.csv(file.path(zroot, sprintf("result/%s/%sTFAiteration19.csv", cl, cl)), header = FALSE))
  rownames(cmf) <- rownames(vp)            # authors: names(TFA_CMF) = names(TFA_VP) (prior rows, sorted)
  stopifnot(identical(rownames(Z), rownames(vp)), ncol(Z) == ncol(vp), ncol(cmf) == ncol(vp))
  stopifnot(identical(colnames(Z)[1:k], colnames(vp)[1:k]))
  # unit names: methods/*_units.txt (A375 GSM_TF; MCF7 TF names after replicate averaging)
  cat(cl, "deposited unit columns:", paste(colnames(vp)[1:k], collapse = ","), "\n")
  stopifnot(identical(colnames(vp)[1:k], units))
  for (nm in c("TIGER", "VIPER", "CMF")) {
    m <- switch(nm, TIGER = Z, VIPER = vp, CMF = cmf)[, 1:k, drop = FALSE]
    colnames(m) <- units
    write.table(data.frame(tf = rownames(m), m, check.names = FALSE), file.path(out, sprintf("%s_%s.tsv", cl, nm)),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
  cat(cl, "TIGER loocv/elpd present:", !is.null(tg$elpd_loo), "\n")
}
