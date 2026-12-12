# Check that the validation pipeline still reproduces its committed outputs.
#   Rscript validation/make_figures.R && Rscript validation/check_same.R [git_ref]
# 1. Rescores the risk backtest from the raw forecasts (if present locally) and compares with the
#    committed validation/results/risk_backtest*.rds.
# 2. Compares every docs/figures/*.png pixel by pixel with the version at git_ref (default HEAD).
# Exits non-zero on any difference. Package-level numbers are pinned by tests/testthat/test-golden.R.
args <- commandArgs(trailingOnly = TRUE)
ref <- if (length(args)) args[1] else "HEAD"
ok <- TRUE
report <- function(what, same) { cat(sprintf("%-38s %s\n", what, if (isTRUE(same)) "same" else paste("DIFFERENT:", same))); ok <<- ok && isTRUE(same) }
git_file <- function(path) {
  tmp <- tempfile(fileext = paste0(".", tools::file_ext(path)))
  status <- system2("git", c("show", shQuote(paste0(ref, ":", path))), stdout = tmp, stderr = FALSE)
  if (status != 0) NULL else tmp
}

res <- "validation/results"
for (mode in c("gauss", "t")) {
  raw <- file.path(res, c(gauss = "risk_backtest_raw.rds", t = "risk_backtest_t_raw.rds")[[mode]])
  out <- file.path(res, c(gauss = "risk_backtest.rds", t = "risk_backtest_t.rds")[[mode]])
  if (!file.exists(raw)) { cat(sprintf("%-38s skipped (no %s)\n", basename(out), basename(raw))); next }
  committed <- git_file(out)
  status <- system2("Rscript", c("validation/score_risk_backtest.R", mode, if (mode == "gauss") "1370"), stdout = FALSE)
  report(basename(out), if (status != 0) "scorer failed" else all.equal(readRDS(committed), readRDS(out)))
}

for (f in list.files("docs/figures", "\\.png$", full.names = TRUE)) {
  old <- git_file(f)
  if (is.null(old)) { report(basename(f), "not in git_ref"); next }
  a <- png::readPNG(old); b <- png::readPNG(f)
  report(basename(f), if (!identical(dim(a), dim(b))) "size changed" else
    if (max(abs(a - b)) == 0) TRUE else sprintf("%.2f%% of pixels differ", 100 * mean(a != b)))
}
if (!ok) quit(status = 1L)
cat("All outputs reproduced.\n")
