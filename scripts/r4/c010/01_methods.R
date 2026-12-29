# C010 (TIGER, Chen & Padi 2024) round-4: rebuild the method inputs exactly as in the authors' Zenodo code
# (TIGER_zenodo/code/A375.R, MCF7.R), check the reconstruction against deposited files, re-run VIPER (check),
# run the decoupleR methods (not deposited), and write score matrices (candidate TF x unit) for scoring in python.
# Usage: Rscript 01_methods.R <zenodo_root> <dorothea_1.6.0_dir> <outdir>
suppressPackageStartupMessages({library(viper); library(decoupleR); library(dplyr)})
args <- commandArgs(TRUE)
zroot <- args[1]; dodir <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
load(file.path(dodir, "dorothea/data/dorothea_hs_pancancer.rda"))   # dorothea 1.6.0 (as in the paper)
sink(file.path(out, "01_methods.log"), split = TRUE)
cat("dorothea_hs_pancancer rows:", nrow(dorothea_hs_pancancer), "\n")
cat("viper", as.character(packageVersion("viper")), "decoupleR", as.character(packageVersion("decoupleR")), "\n")

df2regulon <- function(df) {  # as in TIGER package (net -> viper regulon)
  regs <- lapply(split(df, df$tf), function(d) {
    tfmode <- d$mor; names(tfmode) <- d$target
    list(tfmode = tfmode, likelihood = rep(1, length(tfmode)))
  }); regs
}
el2adj <- function(el) {  # TIGER::el2adj: edge list (tf, target, mor) -> TF x gene
  tfs <- unique(el[[1]]); tgs <- unique(el[[2]])
  m <- matrix(0, length(tfs), length(tgs), dimnames = list(tfs, tgs))
  m[cbind(match(el[[1]], tfs), match(el[[2]], tgs))] <- el[[3]]; m
}

prep <- function(cl, noTF = NULL, restore = FALSE) {
  expr <- readRDS(file.path(zroot, sprintf("data/%s/expression/%s_expr.rds", cl, cl)))
  perturbed_TF <- sapply(strsplit(colnames(expr), "_"), tail, 1)
  if (cl == "MCF7") {
    if (!restore) {
      expr <- expr[, !perturbed_TF %in% noTF]
    } else {
      expr <- expr[, !perturbed_TF %in% setdiff(noTF, restore_set)]
    }
    perturbed_TF <- sapply(strsplit(colnames(expr), "_"), tail, 1)
    dups <- setdiff(unique(perturbed_TF[duplicated(perturbed_TF)]), c("CONTROL", "UNTREATED"))
    avg <- sapply(dups, function(t) rowMeans(expr[, perturbed_TF %in% t, drop = FALSE]))
    expr <- cbind(avg, expr[, !perturbed_TF %in% dups])
    perturbed_TF <- sapply(strsplit(colnames(expr), "_"), tail, 1)
  }
  df <- as.data.frame(dorothea_hs_pancancer)
  df <- df[df$tf %in% perturbed_TF, ]
  regulon <- df2regulon(df)
  if (cl == "A375") {
    ind <- c(which(perturbed_TF %in% names(regulon)), which(perturbed_TF == "UNTREATED"))
    expr <- expr[, ind]
    expr <- expr[order(rownames(expr)), order(colnames(expr))]
    nc <- ncol(expr); ctrl <- (nc - 1):nc
    stopifnot(all(grepl("UNTREATED$", colnames(expr)[ctrl])))
    sdv <- apply(expr, 1, sd)
    expr <- (expr - rowMeans(expr[, ctrl])) / sdv
    kd <- setdiff(seq_len(nc), ctrl)
  } else {
    ind_TF <- which(perturbed_TF %in% names(regulon))
    ind_C <- which(perturbed_TF %in% c("CONTROL", "UNTREATED"))
    expr <- expr[, c(ind_TF, ind_C)]
    perturbed_TF <- sapply(strsplit(colnames(expr), "_"), tail, 1)
    colnames(expr) <- perturbed_TF
    sdv <- apply(expr, 1, sd)
    nc <- ncol(expr); nk <- length(ind_TF)
    stopifnot(colnames(expr)[nc] == "UNTREATED")   # authors: expr - expr[,29]
    expr <- (expr - expr[, nc]) / sdv
    expr <- expr[order(rownames(expr)), c(order(colnames(expr)[1:nk]), (nk + 1):nc)]
    kd <- seq_len(nk)
  }
  prior <- el2adj(df[, c("tf", "target", "mor")])
  prior <- prior[, colnames(prior) %in% rownames(expr)]
  prior <- prior[order(rownames(prior)), order(colnames(prior))]
  regulon <- regulon[order(names(regulon))]
  list(expr = expr, prior = prior, regulon = regulon, df = df, kd = kd)
}

noTF <- c("ARHGEF1","CCNG2","CDKN2A","FOXJ2","FOXP1","ID1","JUND","PAX3","POLR2A","STAT5B","ETV7","BCL2","CEBPB","HIF1A")
restore_set <- noTF  # S1: restore all; only those with a DoRothEA regulon enter the candidate set

run_all <- function(p, tag, check = TRUE, cl = NULL) {
  expr <- p$expr; kd <- p$kd
  unit <- colnames(expr)[kd]
  tfs <- names(p$regulon)
  cat(tag, ": units", length(kd), " candidate TFs", length(tfs), " genes", nrow(expr), "\n")
  res <- list()
  vp <- viper(eset = expr, regulon = p$regulon, minsize = 0, nes = TRUE, method = "none",
              eset.filter = FALSE, pleiotropy = FALSE, verbose = FALSE)
  res$VIPER_rerun <- vp[, kd]
  if (check) {
    dep <- readRDS(file.path(zroot, sprintf("result/%s/VIPER.rds", cl)))
    dk <- seq_along(kd)  # compare the perturbation units (control columns have duplicated names in MCF7)
    cat("  VIPER rerun vs deposited (units): dim", dim(dep[, dk]), " max|diff|", max(abs(dep[, dk] - vp[rownames(dep), kd])),
        " colnames equal:", identical(colnames(dep)[dk], colnames(vp)[kd]), "\n")
    tg <- intersect(colnames(p$prior), rownames(expr))
    cmf_in <- as.matrix(read.csv(file.path(zroot, sprintf("data/%s/CMF/expr.csv", cl)), header = FALSE))
    cat("  input reconstruction vs deposited CMF/expr.csv: dim", dim(cmf_in), " max|diff|",
        max(abs(cmf_in - expr[tg, ])), "\n")
  }
  net <- p$df %>% transmute(source = tf, target = target, mor = mor, likelihood = 1)
  m <- as.matrix(expr); colnames(m) <- make.unique(colnames(m))  # decoupleR needs unique names; units keep theirs
  for (meth in c("gsva", "mlm", "ulm", "wmean", "wsum", "aucell")) {
    r <- switch(meth,
      gsva = run_gsva(m, net, minsize = 5),
      mlm = run_mlm(m, net, minsize = 5),
      ulm = run_ulm(m, net, minsize = 5),
      wmean = run_wmean(m, net, minsize = 5, times = 100, seed = 42),
      wsum = run_wsum(m, net, minsize = 5, times = 100, seed = 42),
      aucell = run_aucell(m, net, minsize = 5, nproc = 1, seed = 42))
    st <- if (meth %in% c("wmean", "wsum")) meth else unique(r$statistic)[1]
    r <- r[r$statistic == st, ]
    w <- tidyr::pivot_wider(r[, c("source", "condition", "score")], names_from = condition, values_from = score)
    mm <- as.matrix(w[, -1]); rownames(mm) <- w$source
    full <- matrix(NA_real_, length(tfs), length(unit), dimnames = list(tfs, unit))
    full[intersect(tfs, rownames(mm)), ] <- mm[intersect(tfs, rownames(mm)), unit]
    res[[toupper(meth)]] <- full
    cat("  decoupleR", meth, "statistic", st, " TFs scored", sum(rowSums(!is.na(full)) > 0), "\n")
  }
  for (nm in names(res)) {
    write.table(data.frame(tf = rownames(res[[nm]]), res[[nm]], check.names = FALSE),
                file.path(out, sprintf("%s_%s.tsv", tag, nm)), sep = "\t", quote = FALSE, row.names = FALSE)
  }
  # normalised input for the candidate TF genes only (own-mRNA is built from this in python, label-free)
  e <- expr[intersect(tfs, rownames(expr)), kd, drop = FALSE]
  write.table(data.frame(gene = rownames(e), e, check.names = FALSE), file.path(out, sprintf("%s_input_candidates.tsv", tag)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(tfs, file.path(out, sprintf("%s_candidates.txt", tag)))
  writeLines(setdiff(tfs, rownames(expr)), file.path(out, sprintf("%s_candidates_unmeasured.txt", tag)))
  writeLines(unit, file.path(out, sprintf("%s_units.txt", tag)))
  invisible(res)
}

set.seed(42)
pa <- prep("A375"); run_all(pa, "A375", TRUE, "A375")
pm <- prep("MCF7", noTF); run_all(pm, "MCF7", TRUE, "MCF7")
# S1: restore the MCF7 perturbations excluded on own-expression / reliability grounds
pm1 <- prep("MCF7", noTF, restore = TRUE)
cat("S1 restored candidate TFs:", paste(setdiff(names(pm1$regulon), names(pm$regulon)), collapse = ","), "\n")
run_all(pm1, "MCF7_S1restore", FALSE)
sink()
