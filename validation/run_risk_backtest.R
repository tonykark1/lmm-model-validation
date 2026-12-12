# Real-data risk backtest: ECB AAA euro curve, Aug 2007 - Nov 2026. Each day the model variants
# forecast the 1-day and 10-day P&L of 5 swap books by Monte Carlo; forecasts are scored against
# the realized curve moves.
#   Rscript validation/run_risk_backtest.R gauss [cores] [n_paths] [chunk_days]
#       27 Gaussian variants (3 vol estimators x 3 vol shapes x 3 correlation structures)
#   Rscript validation/run_risk_backtest.R t     [cores] [n_paths] [chunk_days]
#       8 Student-t variants (hist250 / ewma97 x sln / n x t5 / fitted nu), same days, books and seeds
# Chunks are checkpointed under validation/results/, so a rerun resumes. Gaussian-only options:
# RISK_DIR (checkpoint dir) and RISK_MAX_CHUNKS (smoke test, or the 200k-path first leg; see README).
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "gauss"
stopifnot(mode %in% c("gauss", "t"))
cores <- if (length(args) >= 2) as.integer(args[2]) else 20L
n_paths <- if (length(args) >= 3) as.integer(args[3]) else if (mode == "gauss") 200000L else 20000L
chunk <- if (length(args) >= 4) as.integer(args[4]) else 10L
out_dir <- "validation/results"
dir <- if (mode == "gauss") Sys.getenv("RISK_DIR", file.path(out_dir, "risk_chunks")) else file.path(out_dir, "risk_t_chunks")
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
variants <- if (mode == "gauss") risk_variants() else
  expand.grid(shock = c("t5", "t_est"), dist = c("sln", "n"), vol = c("hist250", "ewma97"), corr = "full",
              stringsAsFactors = FALSE)[, c("vol", "dist", "corr", "shock")]

ctx <- risk_backtest_context()
days <- 751:(length(ctx$dates) - 10L)                  # first forecast needs 750 days of history
chunks <- split(days, ceiling(seq_along(days) / chunk))
files <- file.path(dir, sprintf("chunk_%04d.rds", seq_along(chunks)))
todo <- which(!file.exists(files))
if (mode == "gauss" && nzchar(Sys.getenv("RISK_MAX_CHUNKS"))) {
  mx <- as.integer(Sys.getenv("RISK_MAX_CHUNKS")); todo <- head(todo, mx); files <- files[seq_len(mx)]
}
cat(sprintf("%s: %s, %d forecast days (%s to %s), %d chunks to run, %d paths, %d cores, %d variants\n", format(Sys.time()),
            mode, length(days), ctx$dates[min(days)], ctx$dates[max(days)], length(todo), n_paths, cores, nrow(variants)))
t0 <- Sys.time()
job <- function(i, chunks, files, n_paths, variants) {
  ctx <- rateslmm::risk_backtest_context()
  r <- lapply(chunks[[i]], function(t) rateslmm::risk_backtest_day(t, ctx, n_paths = n_paths, variants = variants))
  partial <- paste0(files[i], ".tmp")                  # write then rename: no half-written checkpoints
  saveRDS(list(pnl = do.call(rbind, lapply(r, `[[`, "pnl")), diag = do.call(rbind, lapply(r, `[[`, "diag"))), partial)
  if (!file.rename(partial, files[i])) stop("could not finish checkpoint ", files[i])
  i
}
if (length(todo)) {
  cl <- parallel::makePSOCKcluster(cores, outfile = "")
  parallel::clusterEvalQ(cl, suppressMessages(library(rateslmm)))
  parallel::clusterExport(cl, "job", envir = environment())
  parallel::clusterApplyLB(cl, todo, function(i, ...) {  # load-balanced; report as chunks finish
    out <- job(i, ...); cat(sprintf("[%s] chunk %d done\n", format(Sys.time(), "%H:%M:%S"), i)); out
  }, chunks = chunks, files = files, n_paths = n_paths, variants = variants)
  parallel::stopCluster(cl)
}
parts <- lapply(files, readRDS)
res <- list(pnl = do.call(rbind, lapply(parts, `[[`, "pnl")), diag = do.call(rbind, lapply(parts, `[[`, "diag")),
            n_paths = n_paths, hours = as.numeric(difftime(Sys.time(), t0, units = "hours")), data_end = max(ctx$dates))
saveRDS(res, file.path(out_dir, if (mode == "gauss") "risk_backtest_raw.rds" else "risk_backtest_t_raw.rds"), compress = "xz")
cat(sprintf("%.2f hours. Score with: Rscript validation/score_risk_backtest.R %s\n", res$hours, mode))
