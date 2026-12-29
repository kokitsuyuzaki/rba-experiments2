# C015 approximate reproduction: msVIPER on GSE17172 (FOXM1, MYB in ST486) with the public B-cell U95 regulon (bcellViper),
# which is NOT the 633-regulator network of the original (that network is not distributed). run_type = independent_reimpl.
# Signature: Student t (equal variance) perturbed vs NT on MAS5 log2, highest-mean probe per gene (as in c015_ownmrna.py).
# Null: analytic (gene shuffling equivalent; < 5 samples per group, as the original Methods allow).
suppressMessages({library(viper); library(bcellViper)})
data(bcellViper)
args <- commandArgs(trailingOnly = TRUE); out <- args[1]
mfile <- "/data/rba2/raw/r4/c015/geo_matrix/GSE17172_series_matrix.txt.gz"
afile <- "/data/rba2/raw/r4/c015/gpl_annot/GPL8300.annot.gz"
x <- read.delim(gzfile(mfile), comment.char = "!", check.names = FALSE, row.names = 1)
al <- readLines(gzfile(afile)); al <- al[!grepl("^[!#^]", al)]
an <- read.delim(text = al, check.names = FALSE, colClasses = "character")[, c("ID", "Gene symbol")]
an <- an[an[, 2] != "" & !grepl("///", an[, 2]), ]
ctrl <- c("GSM429563", "GSM429564", "GSM429565")
sets <- list(FOXM1 = c("GSM429557", "GSM429558", "GSM429559"), MYB = c("GSM429560", "GSM429561", "GSM429562"))
res <- list(); allnes <- list()
set.seed(20261228)
for (tf in names(sets)) {
  X <- as.matrix(x[an$ID[an$ID %in% rownames(x)], c(ctrl, sets[[tf]])])
  sym <- an[match(rownames(X), an$ID), 2]
  o <- order(rowMeans(X), decreasing = TRUE); X <- X[o, ]; sym <- sym[o]
  X <- X[!duplicated(sym), ]; rownames(X) <- sym[!duplicated(sym)]
  tt <- apply(X, 1, function(v) t.test(v[4:6], v[1:3], var.equal = TRUE)$statistic)
  for (pc in c(FALSE, TRUE)) {
    mrs <- msviper(tt, regulon, minsize = 25, pleiotropy = pc, verbose = FALSE)
    nes <- mrs$es$nes
    allnes[[paste(tf, ifelse(pc, "3T_IC_PC", "3T_IC"), sep = "|")]] <- nes
    r <- rank(nes)[tf]  # most negative NES (most inactivated) = rank 1
    res[[length(res) + 1]] <- data.frame(tf = tf, variant = ifelse(pc, "3T_IC_PC", "3T_IC"), n_regulators = length(nes),
                                         rank = unname(r), nes = unname(nes[tf]), p = unname(mrs$es$p.value[tf]))
  }
}
res <- do.call(rbind, res)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
regs <- sort(names(regulon))
W <- sapply(allnes, function(v) v[regs]); rownames(W) <- regs
write.table(data.frame(regulator = regs, W, check.names = FALSE), sub("\\.tsv$", "_nes.tsv", out), sep = "\t", quote = FALSE, row.names = FALSE)
cat("viper", as.character(packageVersion("viper")), "bcellViper", as.character(packageVersion("bcellViper")), "\n")
