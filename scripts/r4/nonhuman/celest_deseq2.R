# nonhuman_celest additional condition, step 2: DESeq2 Wald statistic (treatment vs control) per experiment.
# No developmental-age (RAPToR) correction. Output: /data/rba2/runs/r4_nonhuman_v1/celest/de_stat.tsv (gseq x experiment)
# Run: nice -n 10 /data/conda/envs/rba2-nonhuman-deseq2/bin/Rscript scripts/r4/nonhuman/celest_deseq2.R
suppressPackageStartupMessages(library(DESeq2))
d <- "/data/rba2/runs/r4_nonhuman_v1/celest"
fs <- list.files(file.path(d, "counts"), pattern = "tsv$", full.names = TRUE)
res <- list(); info <- list()
for (f in fs) {
  e <- sub(".tsv", "", basename(f))
  m <- as.matrix(read.delim(f, row.names = 1, check.names = FALSE))
  cond <- factor(ifelse(startsWith(colnames(m), "T_"), "T", "C"), levels = c("C", "T"))
  dds <- DESeqDataSetFromMatrix(m, data.frame(cond = cond, row.names = colnames(m)), ~cond)
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = c("cond", "T", "C"))
  res[[e]] <- setNames(r$stat, rownames(r))
  info[[e]] <- data.frame(experiment = e, n_genes = nrow(r), n_stat_na = sum(is.na(r$stat)))
}
genes <- sort(unique(unlist(lapply(res, names))))
out <- sapply(res, function(v) v[genes]); rownames(out) <- genes
write.table(out, file.path(d, "de_stat.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(do.call(rbind, info), file.path(d, "de_info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("DESeq2", as.character(packageVersion("DESeq2")), "experiments", length(res), "\n")
