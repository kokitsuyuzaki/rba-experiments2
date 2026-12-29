# NOTE: started but stopped (CPU-starved; see /data/rba2/runs/r4_gedi_v1/02_eval_decoupler_STOPPED.txt); R2 used 02b_eval_decoupler_py.py.
# GEDI Supp Fig 11 reproduction (R2): decoupleR ulm / wmean / mlm on the evaluation batch with signatures learned on the
# other batch (scoreMarkers mean.logFC.cohen, all genes as weighted targets). env: rba2-r (decoupleR 2.16.0; original 2.8.0).
suppressMessages({library(decoupleR); library(Matrix)})
RUN <- "/data/rba2/runs/r4_gedi_v1"
L <- readMM(file.path(RUN, "logcounts_all.mtx")); rownames(L) <- readLines(file.path(RUN, "genes.txt")); colnames(L) <- readLines(file.path(RUN, "cells.txt"))
meta <- read.delim(file.path(RUN, "cells.tsv"), stringsAsFactors = FALSE)
sig <- read.delim(file.path(RUN, "train_signatures.tsv"), stringsAsFactors = FALSE)
out <- list()
for (tb in c("1", "2")) {
  eb <- ifelse(tb == "1", "2", "1")
  m <- as.matrix(L[, meta$cell[meta$batch == eb]])
  net <- sig[sig$train_batch == tb & is.finite(sig$cohen), c("tf", "gene", "cohen")]
  colnames(net) <- c("source", "target", "mor")
  for (meth in c("ulm", "wmean", "mlm")) {
    r <- switch(meth,
      ulm = run_ulm(m, net, .source = "source", .target = "target", .mor = "mor", minsize = 5),
      wmean = run_wmean(m, net, .source = "source", .target = "target", .mor = "mor", minsize = 5, times = 100, seed = 42),
      mlm = run_mlm(m, net, .source = "source", .target = "target", .mor = "mor", minsize = 5))
    if (meth == "wmean") r <- r[r$statistic == "norm_wmean", ]
    r$method <- ifelse(meth == "wmean", "wmean", meth); r$train_batch <- tb; r$eval_batch <- eb
    out[[length(out) + 1]] <- as.data.frame(r[, c("method", "train_batch", "eval_batch", "source", "condition", "score")])
  }
}
write.table(do.call(rbind, out), gzfile(file.path(RUN, "eval_decoupler_scores.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(RUN, "sessionInfo_decoupler.txt"))
