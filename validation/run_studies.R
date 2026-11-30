# Run the Monte Carlo validation studies and save summary results.
#
#   Rscript validation/run_studies.R report    [cores]   # ~minutes, feeds the report
#   Rscript validation/run_studies.R overnight [cores]   # ~hours, reference-grade numbers
#
# Results: validation/results/<size>.rds (a named list, one entry per study).
# Each study runs independent batches with their own seeds and keeps only summaries,
# so memory per worker stays under ~1 GB. Safe to re-run; it overwrites the file.
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
size <- if (length(args) >= 1) args[1] else "report"
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores(logical = FALSE) - 2L)
stopifnot(size %in% c("report", "overnight"))

cfg <- list(
  report = list(conv_ns = c(500, 1000, 2000, 4000, 8000, 16000, 32000, 64000),
                cov_seeds = 100L, cov_paths = 4000L,
                anti_paths = 8000L, anti_seeds = 8L,
                ts_steps = c(1L, 2L, 4L, 8L), ts_paths = 40000L, ts_batches = 4L,
                berm_paths = 20000L, berm_outer = 400L, berm_inner = 400L,
                reb_batches = 0L),                        # figure 5 covers this at report size
  overnight = list(conv_ns = 1000 * 2^(0:10),            # up to ~1M paths (batched by memory below)
                   cov_seeds = 500L, cov_paths = 8000L,
                   anti_paths = 40000L, anti_seeds = 40L,
                   ts_steps = c(1L, 2L, 4L, 8L, 16L, 32L), ts_paths = 40000L, ts_batches = 100L,
                   berm_paths = 100000L, berm_outer = 20000L, berm_inner = 2000L,
                   reb_batches = 100L)                     # 4M paths per cell, both accrual variants
)[[size]]

out_dir <- "validation/results"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
res <- list(meta = list(size = size, cores = cores, started = Sys.time(), R = R.version.string))
out_file <- file.path(out_dir, paste0(size, ".rds"))
timed <- function(name, expr) {
  t0 <- Sys.time(); message(sprintf("[%s] %s ...", format(t0, "%H:%M:%S"), name))
  v <- force(expr)
  message(sprintf("    done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  v
}
checkpoint <- function() saveRDS(res, out_file)   # partial results survive an interrupted run

# convergence: path counts above 64k are run as pooled 64k batches to bound memory
res$convergence <- timed("convergence", {
  small <- cfg$conv_ns[cfg$conv_ns <= 64000]
  cv <- study_convergence(small, cores = cores)
  for (n in cfg$conv_ns[cfg$conv_ns > 64000]) {
    k <- n / 64000
    parts <- do.call(rbind, lapply(seq_len(k), function(s) study_convergence(64000, seed = 100L + s)))
    cv <- rbind(cv, data.frame(n_paths = n, price = mean(parts$price), se = sqrt(sum(parts$se^2)) / k, black = parts$black[1]))
  }
  cv
}); checkpoint()
res$coverage <- timed("coverage", study_coverage(cfg$cov_seeds, cfg$cov_paths, cores = cores)); checkpoint()
res$antithetic <- timed("antithetic", study_antithetic(cfg$anti_paths, cfg$anti_seeds, cores = cores)); checkpoint()
res$timestep <- timed("timestep", study_timestep(cfg$ts_steps, n_paths = cfg$ts_paths, n_batches = cfg$ts_batches, cores = cores)); checkpoint()
res$bermudan <- timed("bermudan bounds", study_bermudan_bounds(n_paths = cfg$berm_paths, n_outer = cfg$berm_outer,
                                                               n_inner = cfg$berm_inner, cores = cores)); checkpoint()
if (cfg$reb_batches > 0) {
  res$rebonato <- timed("rebonato gap", rbind(
    study_rebonato_gap(cfg$reb_batches, accrual = "act360", cores = cores),
    study_rebonato_gap(cfg$reb_batches, accrual = "time", cores = cores))); checkpoint()
}
res$meta$finished <- Sys.time()
checkpoint()
message("saved ", out_file)
