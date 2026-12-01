# Targeted probe: is the 0.044 bp residual bias of the 3y caplet (overnight
# convergence study) drift discretisation or noise? Fresh seeds, 16 x 64k paths
# per (scheme, steps). Writes validation/results/probe_caplet_bias.rds.
suppressMessages(library(rateslmm))
res <- study_timestep(steps = c(1L, 4L, 16L), schemes = c("euler", "pc"), n_paths = 64000L,
                      n_batches = 16L, i = 12L, cores = 10L)
res$z <- res$bias_bp / res$se_bp
print(res)
saveRDS(res, "validation/results/probe_caplet_bias.rds")
