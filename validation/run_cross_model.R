# Cross-model Bermudan (roadmap D): HW1F tree vs LMM (1 factor .. strongly
# decorrelated), all fitted to the same co-terminal Europeans.
# Writes validation/results/cross_model.rds.   Rscript validation/run_cross_model.R [cores]
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 10L
t0 <- Sys.time()
res <- study_cross_model(n_paths = 50000L, a_grid = c(0.001, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5),
                         ab_betas = c(0, 0.1, 1), n_outer = 1000L, n_inner = 1000L, tree_spq = 32L, cores = cores)
attr(res, "elapsed_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(res, "validation/results/cross_model.rds")
print(res$targets, digits = 4); cat("strike", res$strike, "\n"); str(res$hw)
print(res$hw_sweep, digits = 4); print(res$lmm, digits = 4); print(res$bounds, digits = 4)
cat(sprintf("%.1f min\n", attr(res, "elapsed_min")))
