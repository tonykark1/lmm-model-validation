# Export the inputs of the cross-model Bermudan (report section 9) for the QuantLib cross-check.
#   Rscript validation/quantlib_inputs.R      ->  validation/results/quantlib_inputs.csv
# then: python validation/quantlib_crosscheck.py   (needs `pip install QuantLib`)
suppressMessages(library(rateslmm))
fx <- study_fixture()
x <- readRDS("validation/results/cross_model.rds")
P0 <- lmm_discount_function(fx, fx$P0_fix1)
nodes <- c(0, fx$T_fix[1], fx$T_pay)
out <- rbind(data.frame(key = "node", t = nodes, value = P0(nodes)),
             data.frame(key = c("a", "sigma", "strike"), t = NA, value = c(x$hw$a, x$hw$sigma, x$strike)),
             data.frame(key = "rateslmm_euro_jamshidian", t = fx$T_fix[c(5, 9, 13, 17)], value = x$hw$euro_jam_bp),
             data.frame(key = "rateslmm_euro_tree", t = fx$T_fix[c(5, 9, 13, 17)], value = x$hw$euro_bp),
             data.frame(key = "rateslmm_bermudan_tree", t = NA, value = x$hw$berm_bp),
             data.frame(key = "rateslmm_bermudan_tree_256", t = NA, value = {   # 8x finer tree (256 steps a quarter)
               l <- lmm_fixed_leg(5L, 20L, fx$deltas, 4L)
               tr <- hw1f_tree(P0, x$hw$a, x$hw$sigma, fx$T_pay[20], 0.25 / 256)
               1e4 * hw1f_bermudan_tree(tr, fx$T_fix[c(5, 9, 13, 17)], fx$T_pay[l$idx], l$tau, x$strike) }))
utils::write.csv(out, "validation/results/quantlib_inputs.csv", row.names = FALSE)
print(out[out$key != "node", ], digits = 10)
