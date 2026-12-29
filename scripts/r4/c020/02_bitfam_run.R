# C020 step 2: BITFAM v1.2.0 model (Stan code verbatim; env patch patches/r4_c020/0001: extdata path + vb seed 100)
# env: rba2-c020-rstan. run_type patched_official_rerun, run_id r4_c020_v1. Single thread, nice 10.
RUN <- "/data/rba2/runs/r4_c020_v1"
BITFAM_EXTDATA <- "/data/rba2/raw/r4/c020/code_unzip/BITFAM/inst/extdata"
suppressMessages(library(rstan))
source(file.path(RUN, "BITFAM.patched.R"))
data <- readRDS(file.path(RUN, "bitfam_input.rds"))   # 5000 HVG x cells, Seurat log-normalised
stopifnot(nrow(data) <= 5000)
t0 <- Sys.time()
res <- BITFAM(data = data, species = "human", ncores = 1)
t1 <- Sys.time()
Z <- apply(rstan::extract(res$Model, "Z")[[1]], c(2, 3), mean); rownames(Z) <- res$Cell_names; colnames(Z) <- res$TF_used
W <- apply(rstan::extract(res$Model, "W")[[1]], c(2, 3), mean); rownames(W) <- res$Genes; colnames(W) <- res$TF_used
write.table(Z, file.path(RUN, "bitfam_Z_mean.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(W, file.path(RUN, "bitfam_W_mean.tsv"), sep = "\t", quote = FALSE, col.names = NA)
writeLines(c(paste("start", t0), paste("end", t1), paste("elapsed_h", round(as.numeric(difftime(t1, t0, units = "hours")), 3)),
             paste("n_TF_used", length(res$TF_used))), file.path(RUN, "bitfam_timing.txt"))
writeLines(capture.output(sessionInfo()), file.path(RUN, "sessionInfo_bitfam.txt"))
file.create(file.path(RUN, "BITFAM_DONE"))
