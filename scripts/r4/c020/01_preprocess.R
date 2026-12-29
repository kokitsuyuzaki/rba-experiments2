# C020 (BITFAM, Gao 2021) step 1: BITFAM_preprocess-equivalent on the Holland/03 Genga CRISPRi matrix.
# env: rba2-metatf (Seurat 4.3.0.1). run_id r4_c020_v1. Same calls as BITFAM v1.2.0 R/BITFAM_preprocess.R:
#   CreateSeuratObject(counts, min.cells = 3, min.features = 200); NormalizeData; FindVariableFeatures(nfeatures = 5000)
suppressMessages(library(Seurat)); library(Matrix)
D <- "/data/rba2/raw/p03/data_zenodo/in_vitro_benchmark/crispri"; RUN <- "/data/rba2/runs/r4_c020_v1"
e <- new.env(); load(file.path(D, "count_matrix.RData"), e); X <- get(ls(e)[1], e)        # cells x genes
g <- new.env(); load(file.path(D, "guide_matrix.RData"), g); G <- get(ls(g)[1], g)
b <- new.env(); load(file.path(D, "batch_matrix.RData"), b); B <- get(ls(b)[1], b)
stopifnot(all(rowSums(G) == 1), identical(rownames(G), rownames(X)))
counts <- Matrix(t(X), sparse = TRUE)
so <- CreateSeuratObject(counts = counts, min.cells = 3, min.features = 200)
so <- NormalizeData(so)
so <- FindVariableFeatures(so, nfeatures = 5000)
hv <- VariableFeatures(so)
norm <- GetAssayData(so, slot = "data")
cat("cells", ncol(norm), "genes", nrow(norm), "HVG", length(hv), "\n")
guide <- colnames(G)[max.col(G)]
meta <- data.frame(cell = rownames(G), guide = guide, tf = sub("-gRNA.*", "", guide),
                   batch = colnames(B)[max.col(B)], stringsAsFactors = FALSE)
write.table(meta, file.path(RUN, "cells.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(hv, file.path(RUN, "hvg5000.txt"))
saveRDS(as.matrix(norm[hv, ]), file.path(RUN, "bitfam_input.rds"))           # genes x cells, BITFAM input
writeMM(norm, file.path(RUN, "norm_all.mtx")); writeLines(rownames(norm), file.path(RUN, "norm_all_genes.txt"))
writeLines(colnames(norm), file.path(RUN, "norm_all_cells.txt"))
writeLines(capture.output(sessionInfo()), file.path(RUN, "sessionInfo_preprocess.txt"))
