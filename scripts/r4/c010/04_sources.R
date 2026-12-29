# Overlap map for C010: one row per evaluation unit (A375 14, MCF7 25) plus the S1-restored MCF7 units and
# the samples dropped upstream. Usage: Rscript 04_sources.R <zenodo_root> <run_dir> <out_tsv>
args <- commandArgs(TRUE); zroot <- args[1]; run <- args[2]; outf <- args[3]
rows <- list()
c013f <- file.path(dirname(outf), "r4_c013_sources.tsv")
c013 <- if (file.exists(c013f)) { x <- read.delim(c013f, quote = ""); unique(x$tf[x$accession == "GSE31912"]) } else character(0)
c013 <- unique(c(c013, c(FOXO1A = "FOXO1", FOXO3A = "FOXO3", TEL2 = "ETV7", PIAS = "PIAS1", CDC2 = "CDK1")[intersect(c013, c("FOXO1A","FOXO3A","TEL2","PIAS","CDC2"))]))
add <- function(...) rows[[length(rows) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)
ov07 <- c(ESR1 = "07 B1 ESR1.GSE31912 (same GSMs; contrast vs CONTROL GSM791085-87)",
          NFKB1 = "07 B1 NFKB1.GSE31912 (same GSMs; contrast vs CONTROL GSM791085-87)",
          PAX3 = "07 B1 PAX3.GSE31912 listed (GSM791076,GSM791077) but not in the 130 scored experiments")
for (cl in c("A375", "MCF7")) {
  e <- readRDS(file.path(zroot, sprintf("data/%s/expression/%s_expr.rds", cl, cl)))
  gsm <- sub("_.*", "", colnames(e)); tf <- sapply(strsplit(colnames(e), "_"), tail, 1)
  gse <- if (cl == "A375") "GSE31534" else "GSE31912"
  main_units <- readLines(file.path(run, "methods", sprintf("%s_units.txt", cl)))
  main_tf <- if (cl == "A375") sub(".*_", "", main_units) else main_units
  s1 <- if (cl == "MCF7") readLines(file.path(run, "methods", "MCF7_S1restore_units.txt")) else character(0)
  ctrl <- if (cl == "A375") paste(gsm[tf == "UNTREATED"], collapse = ";") else paste(gsm[tf == "UNTREATED"], collapse = ";")
  for (t in unique(c(main_tf, s1))) {
    g <- paste(gsm[tf == t], collapse = ";")
    role <- if (t %in% main_tf) "Fig3 unit" else "S1 restored (excluded by authors via noTF list)"
    note <- paste0(role, "; siRNA 100 nM 48 h (GEO); TIGER label 'TFKO'; DoRothEA label 'shRNA'",
                   if (sum(tf == t) > 1) "; replicates averaged (authors' MCF7.R)" else "",
                   if (!is.na(ov07[t]) && cl == "MCF7") paste0("; overlap: ", ov07[t]) else "",
                   if (cl == "MCF7" && t %in% c013) "; overlap: C013 (KnockTF2) lists GSE31912 for this TF (dataset level; GSMs not listed there)"
                   else if (cl == "MCF7") "; C013: not listed under this symbol" else "; GSE31534 not in C013 sources")
    add(candidate_id = "C010", figure_panel = if (cl == "A375") "Fig3a" else "Fig3b", source_study = "PMID:22536322",
        accession = gse, samples_or_cells = g,
        control = paste0("normalised to UNTREATED (", ctrl, if (cl == "A375") "; mean of 2" else "; last UNTREATED column only", ")"),
        tf = t, perturbation_type = "siRNA", timepoint = "48h", contrast_id = paste0(cl, ":", t), cell_line = cl, notes = note)
  }
}
add(candidate_id = "C010", figure_panel = "Fig3a", source_study = "PMID:22536322", accession = "GSE31534",
    samples_or_cells = "GSM782746", control = "", tf = "UNTREATED", perturbation_type = "none", timepoint = "48h",
    contrast_id = "dropped_upstream", cell_line = "A375", notes = "dropped by DoRothEA B2 preprocessing ('problematic sample'); absent from the deposited rds")
add(candidate_id = "C010", figure_panel = "Fig3b", source_study = "PMID:22536322", accession = "GSE31912",
    samples_or_cells = "GSM791076;GSM791100", control = "", tf = "PAX3;UNTREATED", perturbation_type = "siRNA;none", timepoint = "48h",
    contrast_id = "dropped_upstream", cell_line = "MCF7", notes = "dropped by DoRothEA B2 preprocessing ('problematic sample'); absent from the deposited rds")
out <- do.call(rbind, rows)
write.table(out, outf, sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(out), "rows\n")
