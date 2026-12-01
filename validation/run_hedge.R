# Swaption delta-hedge backtest (roadmap E2): 2y x 3y ATM payer, hedged with the
# forward swap at 1..256 rebalances a year, at the HW2000 vol and +/- 3 vol points,
# for the humped abcd fixture and a flat 20% vol. Writes validation/results/hedge.rds.
#   Rscript validation/run_hedge.R [cores]
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 10L
t0 <- Sys.time()
res <- study_hedge(n_batches = 10L, n_paths = 20000L, freqs = 2^(0:8), steps_per_period = 64L, cores = cores)
attr(res, "elapsed_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(res, "validation/results/hedge.rds")
for (v in names(res)) {
  cat(sprintf("\n== %s: MC price %.2f bp (se %.2f), MC vol %.4f, mean w %.5f\n", v, res[[v]]$price_bp,
              res[[v]]$price_se_bp, res[[v]]$vol_mc, res[[v]]$w_mean))
  print(res[[v]]$table, digits = 3); print(res[[v]]$slope)
}
cat(sprintf("%.1f min\n", attr(res, "elapsed_min")))
