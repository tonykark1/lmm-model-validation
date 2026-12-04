# Real-data risk backtest (roadmap R): ECB AAA euro curve, Aug 2007 - Nov 2026.
# Each day: 27 model variants (3 vol estimators x 3 vol shapes x 3 correlation
# structures) forecast the 1-day and 10-day P&L of 5 swap books by Monte Carlo;
# the forecasts are scored against the realized curve moves.
#   Rscript validation/run_risk_backtest.R [cores] [n_paths] [chunk_days]
# Chunks are checkpointed to validation/results/risk_chunks/, so a rerun resumes.
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 20L
n_paths <- if (length(args) >= 2) as.integer(args[2]) else 200000L
chunk <- if (length(args) >= 3) as.integer(args[3]) else 10L
dir <- Sys.getenv("RISK_DIR", "validation/results/risk_chunks"); dir.create(dir, showWarnings = FALSE, recursive = TRUE)
ctx <- risk_backtest_context()
days <- 751:(length(ctx$dates) - 10L)                  # first forecast needs 750 days of history
chunks <- split(days, ceiling(seq_along(days) / chunk))
files <- file.path(dir, sprintf("chunk_%04d.rds", seq_along(chunks)))
todo <- which(!file.exists(files))
if (nzchar(Sys.getenv("RISK_MAX_CHUNKS"))) { mx <- as.integer(Sys.getenv("RISK_MAX_CHUNKS")); todo <- head(todo, mx); files <- files[seq_len(mx)] }  # smoke test
cat(sprintf("%s: %d forecast days (%s to %s), %d chunks to run, %d paths, %d cores\n", format(Sys.time()), length(days),
            ctx$dates[min(days)], ctx$dates[max(days)], length(todo), n_paths, cores))
t0 <- Sys.time()
job <- function(i, chunks, files, n_paths) {
  ctx <- rateslmm::risk_backtest_context()
  r <- lapply(chunks[[i]], function(t) rateslmm::risk_backtest_day(t, ctx, n_paths = n_paths))
  res <- list(pnl = do.call(rbind, lapply(r, `[[`, "pnl")), diag = do.call(rbind, lapply(r, `[[`, "diag")))
  saveRDS(res, files[i]); i
}
if (length(todo)) {
  cl <- parallel::makePSOCKcluster(cores, outfile = "")
  parallel::clusterEvalQ(cl, suppressMessages(library(rateslmm)))
  parallel::clusterExport(cl, "job", envir = environment())
  done <- 0L
  # load-balanced; report as chunks finish
  parallel::clusterApplyLB(cl, todo, function(i, ...) {
    out <- job(i, ...); cat(sprintf("[%s] chunk %d done\n", format(Sys.time(), "%H:%M:%S"), i)); out
  }, chunks = chunks, files = files, n_paths = n_paths)
  parallel::stopCluster(cl)
}
el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
parts <- lapply(files, readRDS)
res <- list(pnl = do.call(rbind, lapply(parts, `[[`, "pnl")), diag = do.call(rbind, lapply(parts, `[[`, "diag")),
            n_paths = n_paths, hours = el, data_end = max(ctx$dates))
out_dir <- dirname(dir)
saveRDS(res, file.path(out_dir, "risk_backtest_raw.rds"), compress = "xz")
source("validation/score_risk_backtest.R")
high_path_days <- as.integer(Sys.getenv("RISK_HIGH_PATH_DAYS", "0"))
result <- score_risk_backtest(res, high_path_days)
saveRDS(result, file.path(out_dir, "risk_backtest.rds"))
s <- result$summary
options(width = 200)
cat(sprintf("\n%.2f hours. Summary (1-day, 99%% VaR):\n", el))
print(s[s$horizon == 1, c("vol", "dist", "corr", "book", "n", "coverage", "exc99", "rate99", "kupiec_p", "christ_p", "es_z2", "berk_p", "red_share")], digits = 3)
cat("\n10-day (non-overlapping):\n")
print(s[s$horizon == 10, c("vol", "dist", "corr", "book", "n", "exc99", "rate99", "kupiec_p", "es_z2", "berk_p")], digits = 3)
