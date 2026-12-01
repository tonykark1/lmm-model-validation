context("Rebonato swaption approximation vs LMM Monte Carlo (V6)")

reb_tenor <- function(N = 40L) {
  T_fix <- 0.25 * seq_len(N)
  list(T_fix = T_fix, T_pay = T_fix + 0.25, deltas = rep(0.25, N), F0 = 0.025 + 0.0004 * seq_len(N))
}
P1 <- exp(-0.025 * 0.25)

test_that("Rebonato swap rate matches the model curve; one period = caplet vol", {
  tn <- reb_tenor(); rho <- build_correlation(tn$T_fix, 0.2)
  vol <- 0.15 + 0.002 * seq_along(tn$T_fix)
  sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vol, rho = rho, n_paths = 10L, P0_fix1 = P1)
  leg <- lmm_fixed_leg(5L, 24L, tn$deltas, 4L)
  r <- rebonato_swaption_vol(tn, 5L, 24L, vol, rho, leg$idx, leg$tau, P1)
  s0 <- lmm_swap_rate0(sim, 5L, 24L, leg$idx, leg$tau)
  expect_equal(r$S0, s0$S0, tolerance = 1e-14)
  expect_equal(r$A0, s0$A0, tolerance = 1e-14)
  expect_equal(rebonato_swaption_vol(tn, 9L, 9L, vol, rho, P0_fix1 = P1)$vol, vol[9], tolerance = 1e-12)
  # perfectly correlated, flat vol: swaption vol equals that vol (up to weight drift ~ 0)
  expect_equal(rebonato_swaption_vol(tn, 5L, 24L, rep(0.2, 40), matrix(1, 40, 40), P0_fix1 = P1)$vol, 0.2, tolerance = 1e-12)
  # decorrelation lowers the swaption vol
  expect_lt(r$vol, max(vol[5:24]))
})

test_that("Rebonato agrees with an integrated-vol function (abcd) and the constant-vol shortcut", {
  tn <- reb_tenor(); rho <- build_correlation(tn$T_fix, 0.1)
  p <- c(0, 0, 1, 0.22)                                  # abcd reduces to constant d
  v1 <- rebonato_swaption_vol(tn, 8L, 20L, lmm_abcd_vol_fun(p, tn$T_fix), rho, P0_fix1 = P1)$vol
  v2 <- rebonato_swaption_vol(tn, 8L, 20L, rep(0.22, 40), rho, P0_fix1 = P1)$vol
  expect_equal(v1, v2, tolerance = 1e-10)
})

test_that("V6: Rebonato is within 0.5 vol pt of LMM Monte Carlo for ATM swaptions", {
  tn <- reb_tenor(); rho <- build_correlation(tn$T_fix, 0.1)
  vf <- lmm_abcd_vol_fun(c(0.02, 0.6, 1.1, 0.14), tn$T_fix)
  sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vf, rho = rho, n_paths = 20000L,
                      steps_per_period = 2L, antithetic = TRUE, P0_fix1 = P1, seed = 31L)
  for (eb in list(c(1, 2), c(2, 3), c(3, 5), c(5, 5))) {
    a <- as.integer(eb[1] * 4); b <- as.integer(a + eb[2] * 4 - 1L)
    leg <- lmm_fixed_leg(a, b, tn$deltas, 4L)
    reb <- rebonato_swaption_vol(tn, a, b, vf, rho, leg$idx, leg$tau, P1)
    mc <- price_swaption_mc(sim, a, b, reb$S0, leg$idx, leg$tau)
    mc_vol <- implied_vol_black(mc$price, reb$A0, reb$S0, reb$S0, tn$T_fix[a])
    vega <- reb$A0 * reb$S0 * sqrt(tn$T_fix[a]) * dnorm(0.5 * mc_vol * sqrt(tn$T_fix[a]))
    expect_lt(abs(mc_vol - reb$vol), 0.005 + 3 * mc$se / vega,
              label = sprintf("%gx%g: |MC vol - Rebonato vol|", eb[1], eb[2]))
  }
})

test_that("V6: correlation calibration recovers a known beta", {
  tn <- reb_tenor(); vol <- rep(0.2, 40)
  g <- swaption_grid_indices(tn, c(1, 2, 3, 5), c(1, 2, 5))
  g <- g[!is.na(g$b), ]; g$m <- 4L
  rho_true <- build_correlation(tn$T_fix, 0.35)
  g$vol <- vapply(seq_len(nrow(g)), function(r) {
    leg <- lmm_fixed_leg(g$a[r], g$b[r], tn$deltas, 4L)
    rebonato_swaption_vol(tn, g$a[r], g$b[r], vol, rho_true, leg$idx, leg$tau)$vol
  }, numeric(1))
  cal <- calibrate_correlation_beta(tn, g, vol, approx = "rebonato")
  expect_equal(cal$beta, 0.35, tolerance = 1e-5)
  expect_lt(cal$rmse_bp, 1e-3)
})
