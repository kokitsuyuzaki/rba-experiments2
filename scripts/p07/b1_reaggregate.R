# 07 DoRothEA benchmark: re-aggregate distributed per-regulon NES (B1/B2) with the official accuracy function
# (code/regulons_QC/4_plot_accuracy/lib_accuracy.r::activities2accuracy, unbalanced -> 100 down-samplings, PRROC aucPR).
# Original code sets no seed; we use set.seed(1) and also report 5 seeds for MC spread.
# Usage: Rscript b1_reaggregate.R B1|B2 OUTDIR
args <- commandArgs(TRUE); bench <- args[1]; out <- args[2]
suppressMessages({library(plyr); library(PRROC); library(pROC); library(dplyr)})
src <- "/data/rba2/src/p07_tfbenchmark/code/regulons_QC/4_plot_accuracy/lib_accuracy.r"
code <- readLines(src); code <- code[!grepl("^require\\(ROCR\\)", code)]   # ROCR only used by unused plotting helpers
eval(parse(text = code))
f <- c(B1 = "B1_perturbations/results/aggregated_activities_formated.rdata", B2 = "B2_perturbations/aggregated_activities_formated.rdata")[bench]
load(file.path("/data/rba2/raw/p07/data/regulons_QC", f))
df <- subset(df, ! regulon_dataset %in% c('cnio', 'TOP', 'TOP_PANCANCER'))
df$regulon_dataset[ df$regulon_group == 'GTEx tissue-specific'] <- 'GTEx tissue-specific'
df$regulon_dataset[ df$regulon_group == "GTEx tissue-specific noCOMBAT"] <- "GTEx tissue-specific noCOMBAT"
df$regulon_dataset[ df$regulon_group == "cancer-specific"] <- "cancer-specific"
cat(bench, "experiments", length(unique(df$experiment)), "perturbed TFs", length(unique(df$TF[df$is_TF_perturbed])), "\n")
keep <- df$regulon_evidence %in% c("omnipath_scores", "omnipath_scores_cancer", "consensus", "curated_databases", "ChIP_Seq", "inferred", "TFBS_scanning")
res <- list()
for (s in 1:5) {
  set.seed(s)
  a <- activities2accuracy(df[keep, ], balanced_accuracy = FALSE, performance_method = "aucPR"); a$seed <- s; a$metric <- "aucPR"
  res[[length(res) + 1]] <- a
  if (s == 1) { set.seed(s); r <- activities2accuracy(df[keep, ], balanced_accuracy = FALSE, performance_method = "aucROC"); r$seed <- s; r$metric <- "aucROC"; res[[length(res) + 1]] <- r }
}
R <- do.call(rbind, res)
write.table(R, file.path(out, paste0(bench, "_accuracy.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
print(subset(R, seed == 1 & regulon_evidence == "omnipath_scores"))
