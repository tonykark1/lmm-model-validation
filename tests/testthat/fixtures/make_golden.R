# Regenerate golden.rds from an installed reference build of the package. Only rerun this when a
# result is meant to change, and say why in the commit message.
#   Rscript tests/testthat/fixtures/make_golden.R [library_with_reference_rateslmm]
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(rateslmm, lib.loc = if (length(args)) args[1] else NULL))
source("tests/testthat/fixtures/golden_cases.R")
g <- golden_cases()
saveRDS(g, "tests/testthat/fixtures/golden.rds", version = 2)
cat("saved", length(g), "cases from rateslmm at", find.package("rateslmm"), "\n")
