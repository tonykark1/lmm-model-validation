# Student-t extension of the real-data risk backtest: the same days, books and
# seeds as run_risk_backtest.R, for 8 variants with fat-tailed shocks
# (vol hist250 / ewma97 x shape sln / n x shocks t5 / fitted nu, full correlation).
# Gaussian results are reused from risk_backtest_raw.rds.
#   Rscript validation/run_risk_backtest_t.R [cores] [n_paths]
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 20L
n_paths <- if (length(args) >= 2) as.integer(args[2]) else 20000L
dir <- "validation/results/risk_t_chunks"; dir.create(dir, showWarnings = FALSE, recursive = TRUE)
ctx <- risk_backtest_context(); days <- 751:(length(ctx$dates) - 10L)
chunks <- split(days, ceiling(seq_along(days) / 10L))
files <- file.path(dir, sprintf("chunk_%04d.rds", seq_along(chunks))); todo <- which(!file.exists(files))
variants <- expand.grid(shock = c("t5", "t_est"), dist = c("sln", "n"), vol = c("hist250", "ewma97"), corr = "full",
                        stringsAsFactors = FALSE)[, c("vol", "dist", "corr", "shock")]
cat(sprintf("%s: %d chunks to run, %d paths, %d cores, %d variants\n", format(Sys.time()), length(todo), n_paths, cores, nrow(variants)))
t0 <- Sys.time()
job <- function(i, chunks, files, n_paths, variants) {
  ctx <- rateslmm::risk_backtest_context()
  r <- lapply(chunks[[i]], function(t) rateslmm::risk_backtest_day(t, ctx, n_paths = n_paths, variants = variants))
  result <- list(pnl = do.call(rbind, lapply(r, `[[`, "pnl")),
                 diag = do.call(rbind, lapply(r, `[[`, "diag")))
  partial <- paste0(files[i], ".tmp")
  saveRDS(result, partial)
  if (!file.rename(partial, files[i])) stop("could not finish checkpoint ", files[i])
  i
}
if (length(todo)) {
  cl <- parallel::makePSOCKcluster(cores, outfile = "")
  parallel::clusterEvalQ(cl, suppressMessages(library(rateslmm)))
  parallel::clusterExport(cl, "job", envir = environment())
  parallel::clusterApplyLB(cl, todo, function(i, ...) { out <- job(i, ...); cat(sprintf("[%s] chunk %d done\n", format(Sys.time(), "%H:%M:%S"), i)); out },
                           chunks = chunks, files = files, n_paths = n_paths, variants = variants)
  parallel::stopCluster(cl)
}
parts <- lapply(files, readRDS)
res <- list(pnl = do.call(rbind, lapply(parts, `[[`, "pnl")), diag = do.call(rbind, lapply(parts, `[[`, "diag")),
            n_paths = n_paths, hours = as.numeric(difftime(Sys.time(), t0, units = "hours")))
saveRDS(res, "validation/results/risk_backtest_t_raw.rds", compress = "xz")
cat(sprintf("%.2f hours\n", res$hours))
