# Rebonato and Hull-White (2000) swaption vols vs pooled LMM Monte Carlo on the
# curve-based tenor (4M paths per cell). Writes validation/results/approximations.rds,
# which the validation report uses when present.
#   Rscript validation/run_approximations.R [cores]
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 10L
t0 <- Sys.time()
res <- study_rebonato_gap(n_batches = 100L, accrual = "act360", cores = cores)
attr(res, "elapsed_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(res, "validation/results/approximations.rds")
print(res[, c("expiry", "tenor", "diff_bp", "diff_hw_bp", "se_bp")], digits = 3)
cat(sprintf("mean Rebonato - MC %.1f vol bp, mean HW2000 - MC %.1f vol bp, %.1f min\n",
            mean(res$diff_bp), mean(res$diff_hw_bp), attr(res, "elapsed_min")))
