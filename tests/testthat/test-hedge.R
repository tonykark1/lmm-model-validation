context("Swaption delta-hedge backtest (roadmap E2)")

test_that("one forward = pure Black: hedge error has zero mean and falls like 1/sqrt(n)", {
  # a one-period swaption on the last forward: under the terminal measure the
  # forward is driftless lognormal, so Black hedging is exact in the limit
  tn <- list(F0 = c(0.03, 0.03, 0.03, 0.03, 0.03), deltas = rep(0.25, 5), T_fix = 0.25 * 1:5, T_pay = 0.25 * 2:6)
  r <- hedge_swaption_backtest(tn, 5L, 5L, 1L, rep(0.2, 5), diag(5), freqs = c(4, 16, 64),
                               n_paths = 10000L, steps_per_period = 16L, seed = 11L)
  s <- hedge_summary(r)
  expect_equal(r$w, rep(1, length(r$w)), tolerance = 1e-12)      # annuity measure = terminal measure here
  expect_equal(s$vol_mc, 0.2, tolerance = 0.01)
  tb <- s$table
  expect_lt(abs(tb$mean_bp[3]), 3.5 * tb$se_bp[3])
  expect_gt(tb$sd_bp[1] / tb$sd_bp[3], 3.4)                      # 16x the rebalances: sd / 4
  expect_lt(tb$sd_bp[1] / tb$sd_bp[3], 4.6)
  expect_lt(abs(s$slope[[1]] + 0.5), 0.08)
})

test_that("mis-specified hedge vol: P&L sign follows the vol error; mean matches vega x error", {
  fx <- study_fixture(); rho <- build_correlation(fx$T_fix, fx$beta)
  leg <- lmm_fixed_leg(8L, 19L, fx$deltas, 4L)
  hv <- swaption_vol_hw2000(fx, 8L, 19L, fx$vol, rho, leg$idx, leg$tau, fx$P0_fix1)$vol + c(-0.03, 0, 0.03)
  r <- hedge_swaption_backtest(fx, 8L, 19L, 4L, fx$vol, rho, hedge_vols = hv, freqs = c(2, 8, 64),
                               n_paths = 8000L, steps_per_period = 16L, P0_fix1 = fx$P0_fix1, seed = 12L)
  s <- hedge_summary(r); tb <- s$table
  expect_equal(s$w_mean, 1, tolerance = 0.01)
  at <- function(h, f) tb[tb$hedge_vol == hv[h] & tb$freq == f, ]
  # right vol: spread falls ~ 1/sqrt(n) (2 -> 8 a year: halves)
  ratio <- at(2, 2)$sd_bp / at(2, 8)$sd_bp
  expect_gt(ratio, 1.6); expect_lt(ratio, 2.4)
  # wrong vol at 64 a year: sold too cheap loses on most paths, too dear gains
  expect_lt(at(1, 64)$p_gain, 0.15)
  expect_gt(at(3, 64)$p_gain, 0.85)
  # the mean P&L moves with the premium charged: difference = Black premium difference
  for (h in c(1, 3)) {
    d_mean <- at(h, 64)$mean_bp - at(2, 64)$mean_bp
    d_prem <- at(h, 64)$pred_bp - at(2, 64)$pred_bp
    expect_lt(abs(d_mean - d_prem), 1.5)
    expect_lt(abs(at(h, 64)$vega_pred_bp - at(h, 64)$pred_bp), 0.5)   # first-order vega is enough at 3 vol pts
  }
})

test_that("observer and horizon stop the simulation at expiry", {
  seen <- c()
  out <- lmm_simulate(rep(0.03, 4), rep(0.25, 4), 0.25 * 1:4, vol = rep(0.2, 4), n_paths = 10L,
                      steps_per_period = 2L, observer = function(t, L) seen <<- c(seen, t), horizon = 0.5)
  expect_null(out)
  expect_equal(seen, c(0, 0.125, 0.25, 0.375, 0.5))
})
