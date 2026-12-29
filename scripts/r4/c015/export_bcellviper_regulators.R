# Export the regulator list of the public B-cell U95 regulon (bcellViper) used as a sensitivity candidate set for C015.
suppressMessages(library(bcellViper))
data(bcellViper)
out <- commandArgs(trailingOnly = TRUE)[1]
writeLines(sort(names(regulon)), out)
cat("bcellViper", as.character(packageVersion("bcellViper")), "regulators", length(regulon), "\n")
