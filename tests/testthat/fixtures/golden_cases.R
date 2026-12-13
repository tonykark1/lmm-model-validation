# Deterministic outputs pinned by test-golden.R. Each case returns plain numbers / data frames.
# golden.rds was produced by tests/testthat/fixtures/make_golden.R from the package *before* the
# repo condensation (commit b0cdfef), so the test proves the refactor left results unchanged.
# Pin the orientation used to generate golden.rds on the original platform.
# The same eigenvector and its negative are both valid LAPACK results, but
# reversing a factor changes the path assigned to a fixed random draw.
golden_basis <- function(fl) {
  orientation <- c(-1, -1, 1, 1, 1, -1, 1, -1, 1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1, 1)
  stopifnot(ncol(fl$B) == length(orientation), all(abs(fl$B[1, ]) > 1e-10))
  fl$B <- sweep(fl$B, 2L, orientation * sign(fl$B[1, ]), "*")
  fl
}

golden_cases <- function() {
  # Only the historical fixture gets this basis. Keep production and the
  # package namespace untouched. All paths still use the real simulator.
  simulate <- lmm_simulate
  raw_loadings <- lmm_factor_loadings
  environment(simulate) <- list2env(list(
    lmm_factor_loadings = function(...) golden_basis(raw_loadings(...))
  ), parent = environment(simulate))
  ext <- function(f) utils::read.csv(system.file("extdata", f, package = "rateslmm"))
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ext("ois_example.csv"), val)
  p3 <- projection_curve_bootstrap(disc, val, float_freq = "3M", deposits = ext("deposits_3m.csv"), swaps = ext("swaps_3m.csv"))
  tn <- tenor_from_projection(p3$forwards, val)
  P <- disc$interpolate(tn$ends)
  st <- strip_caplet_vols(tn, P, ext("cap_vols_illustrative.csv"))
  cal <- calibrate_abcd(tn$T_fix, st$vol)
  vf <- lmm_abcd_vol_fun(cal$par, tn$T_fix, ifelse(is.na(cal$k), 1, cal$k))
  rho <- build_correlation(tn$T_fix, 0.1)
  fx <- study_fixture()
  sim_of <- function(...) simulate(fx$F0, fx$deltas, fx$T_fix, fx$T_pay, vol = fx$vol, beta = 0.1, n_paths = 2000L,
                                       antithetic = TRUE, P0_fix1 = fx$P0_fix1, seed = 5L, ...)
  mc <- function(sim) c(caplet = unlist(price_caplet_mc(sim, 12L, sim$F0[12])[c("price", "se")]),
                        swaption = unlist(price_swaption_mc(sim, 8L, 20L, lmm_swap_rate0(sim, 8L, 20L)$S0)[c("price", "se")]))
  leg <- lmm_fixed_leg(8L, 19L, fx$deltas, 4L)
  set.seed(1); C <- stats::cor(matrix(stats::rnorm(400 * 12), 400) %*% chol(exp(-0.2 * abs(outer(1:12, 1:12, "-")))))
  TT <- seq_len(12) / 2
  # eigenvector signs are arbitrary and differ between LAPACK builds: make each column's largest entry positive
  signed <- function(B) { B <- unclass(B); i <- cbind(apply(abs(B), 2L, which.max), seq_len(ncol(B))); sweep(B, 2L, sign(B[i]), "*") }

  list(
    ois_nodes = disc$nodes,
    proj_forwards = p3$forwards,
    black = c(black_price(0.03, c(0.02, 0.03, 0.04), 0.2, 2), bachelier = implied_vol_bachelier(0.004, 0.03, 0.031, 2)),
    caplet_strip = st$vol,
    abcd = c(cal$par, rmse = cal$rmse_bp),
    lmm_terminal_euler = mc(sim_of()),
    lmm_spot_pc = mc(sim_of(measure = "spot", scheme = "pc")),
    lmm_gz = mc(sim_of(scheme = "gz")),
    lmm_shifted = mc(sim_of(shift = 0.02)),
    lmm_rfr = mc(sim_of(rate = "rfr")),
    rebonato = unlist(rebonato_swaption_vol(fx, 8L, 19L, fx$vol, build_correlation(fx$T_fix, 0.1), leg$idx, leg$tau, fx$P0_fix1)[c("vol", "S0", "A0")]),
    hw2000 = swaption_vol_hw2000(fx, 8L, 19L, fx$vol, build_correlation(fx$T_fix, 0.1), leg$idx, leg$tau, fx$P0_fix1)$vol,
    rebonato_curve = rebonato_swaption_vol(tn, 5L, 24L, vf, rho)$vol,
    hw1f_jamshidian = hw1f_payer_swaption_price(disc, val, as.Date("2027-01-04"), as.Date("2032-01-05"), 0.03, 0.05, 0.01),
    bermudan_lsm = { r <- price_bermudan_lsm(sim_of(), c(5L, 9L, 13L, 17L), 20L, 0.031, m = 4L); c(r$price, r$se) },
    risk_corr_full = signed(risk_corr_factor(C, "full", TT)),
    risk_corr_exp = { A <- risk_corr_factor(C, "exp", TT); c(beta = attr(A, "beta"), A %*% t(A)) },
    risk_corr_pca2 = signed(risk_corr_factor(C, "pca2", TT)),
    risk_sim = { set.seed(3); risk_lmm_simulate(rep(0.03, 12), rep(0.006, 12), risk_corr_factor(C, "pca2", TT), "sln", 0.02, 10L, 500L, delta = 0.5)[[1]][1:5, ] },
    backtests = c(kupiec = backtest_kupiec(rep(c(TRUE, FALSE), c(4, 246)), 0.01)[["p_value"]],
                  basel = basel_zone(4), es_z2 = backtest_es_z2(c(1, 3, 5), c(2, 2, 2), c(3, 3, 3))),
    scenarios = scenario_pnl_swaption(disc, val, "2Y", "5Y", vol = 0.25, bumps_bp = c(-100, -10, 10, 100))
  )
}
