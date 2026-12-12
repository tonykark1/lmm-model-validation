context("Curve-scenario P&L by full revaluation")

scen_curve <- function() {
  ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm")); ois$rate <- as.numeric(ois$rate)
  vd <- as.Date("2025-01-02")
  list(vd = vd, curve = ois_bootstrap(ois, valuation_date = vd, fixed_leg_freq = "1M", fixed_leg_dcc = "ACT/360", spot_lag = 2L))
}

test_that("a zero bump gives zero P&L and real bumps do not", {
  x <- scen_curve()
  r <- scenario_pnl_swaption(x$curve, x$vd, "2Y", "5Y", vol = 0.25, bumps_bp = c(0, 10))
  expect_equal(r$pnl[r$bump_bp == 0], c(0, 0, 0), tolerance = 1e-15)
  expect_true(all(abs(r$pnl[r$bump_bp == 10]) > 1e-4))           # > 1 bp of notional for a 10 bp move
})

test_that("payer gains and receiver loses when rates rise", {
  x <- scen_curve()
  p <- scenario_pnl_swaption(x$curve, x$vd, "2Y", "5Y", vol = 0.25, shapes = "parallel", bumps_bp = c(-25, 25))
  r <- scenario_pnl_swaption(x$curve, x$vd, "2Y", "5Y", vol = 0.25, payer = FALSE, shapes = "parallel", bumps_bp = c(-25, 25))
  expect_equal(sign(p$pnl), c(-1, 1)); expect_equal(sign(r$pnl), c(1, -1))
})

test_that("payer minus receiver P&L equals the forward swap's P&L (put-call parity)", {
  x <- scen_curve(); K <- 0.035
  p <- scenario_pnl_swaption(x$curve, x$vd, "3Y", "7Y", vol = 0.3, K = K)
  r <- scenario_pnl_swaption(x$curve, x$vd, "3Y", "7Y", vol = 0.3, K = K, payer = FALSE)
  b <- scenario_pnl_swaption(x$curve, x$vd, "3Y", "7Y", vol = 0.3, K = K, shapes = "parallel", bumps_bp = 0)
  swap_pnl <- p$annuity * (p$forward - K) - b$annuity * (b$forward - K)
  expect_equal(p$pnl - r$pnl, swap_pnl, tolerance = 1e-12)
})

test_that("small-bump P&L matches the Black delta times the forward and annuity moves", {
  x <- scen_curve()
  r <- scenario_pnl_swaption(x$curve, x$vd, "2Y", "5Y", vol = 0.25, shapes = "parallel", bumps_bp = c(-0.01, 0, 0.01))
  b <- r[2, ]; tau <- day_count_fraction(x$vd, add_tenor(x$vd, "2Y"), "ACT/365F")
  g <- swaption_black_price_greeks(b$annuity, b$forward, b$forward, 0.25, tau)
  dF <- (r$forward[3] - r$forward[1]) / 2; dA <- (r$annuity[3] - r$annuity[1]) / 2
  expect_equal((r$pnl[3] - r$pnl[1]) / 2, g$delta_F * dF + g$price / b$annuity * dA, tolerance = 1e-6)
})
