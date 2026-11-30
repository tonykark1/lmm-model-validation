context("HW1F swaption and calibration (V7)")

hw_curve <- function() {
  ois <- data.frame(tenor = c("1M", "3M", "6M", "9M", "1Y", "2Y", "3Y", "5Y", "7Y", "10Y"),
                    rate  = c(0.0280, 0.0290, 0.0305, 0.0315, 0.0320, 0.0330, 0.0340, 0.0350, 0.0355, 0.0360))
  ois_bootstrap(ois, as.Date("2025-01-02"))
}

test_that("ZCB option reduces to intrinsic for zero vol", {
  val <- as.Date("2025-01-02"); disc <- hw_curve()
  T0 <- add_tenor(val, "1Y"); Ti <- add_tenor(val, "2Y")
  P0T0 <- disc$interpolate(T0); P0Ti <- disc$interpolate(Ti)
  p0 <- hw1f_zcb_option(P0T0, P0Ti, P0Ti / P0T0, a = 0.05, sigma = 1e-9, valuation_date = val, T0 = T0, Ti = Ti, call = TRUE)
  expect_lt(abs(p0), 1e-8)
})

test_that("V7: ZCB put matches the Brigo-Mercurio closed form, and Ho-Lee as a -> 0", {
  val <- as.Date("2025-01-02"); disc <- hw_curve()
  T0 <- add_tenor(val, "2Y"); Ti <- add_tenor(val, "7Y")
  P0T0 <- disc$interpolate(T0); P0Ti <- disc$interpolate(Ti)
  t0 <- as.numeric(T0 - val) / 365; ti <- as.numeric(Ti - val) / 365
  bm_put <- function(a, sigma, K) {
    sp <- sigma * sqrt((1 - exp(-2 * a * t0)) / (2 * a)) * (1 - exp(-a * (ti - t0))) / a
    h <- log(P0Ti / (P0T0 * K)) / sp + sp / 2
    K * P0T0 * pnorm(-h + sp) - P0Ti * pnorm(-h)
  }
  for (K in c(0.8, 0.85, 0.9)) for (a in c(0.01, 0.1)) {
    expect_equal(hw1f_zcb_option(P0T0, P0Ti, K, a, 0.012, val, T0, Ti, call = FALSE), bm_put(a, 0.012, K), tolerance = 1e-12)
  }
  # Ho-Lee limit: bond vol = sigma (Ti - T0) sqrt(T0)
  hl <- black_price(P0Ti / P0T0, 0.85, 0.012 * (ti - t0) * sqrt(t0), 1, call = FALSE) * P0T0
  expect_equal(hw1f_zcb_option(P0T0, P0Ti, 0.85, 1e-7, 0.012, val, T0, Ti, call = FALSE), hl, tolerance = 1e-6)
})

test_that("V7: Jamshidian equals direct integration over the Gaussian state", {
  val <- as.Date("2025-01-02"); disc <- hw_curve()
  T0 <- add_tenor(val, "2Y"); Tend <- add_tenor(T0, "5Y")
  sch <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")
  for (a in c(0.02, 0.15)) for (K in sch$F + c(-0.01, 0, 0.01)) {
    sigma <- 0.011
    jam <- hw1f_payer_swaption_price(disc, val, T0, Tend, K, a, sigma)
    # independent: P(T0,Ti;x) = F_i exp(-B_i x - B_i^2 v / 2), x ~ N(0, v) under the T0-forward measure
    v <- sigma^2 / (2 * a) * (1 - exp(-2 * a * as.numeric(T0 - val) / 365))
    B <- (1 - exp(-a * as.numeric(sch$pay_dates - T0) / 365)) / a
    Fb <- disc$interpolate(sch$pay_dates) / sch$P0T0
    cpn <- K * sch$alphas; cpn[length(cpn)] <- cpn[length(cpn)] + 1
    payoff <- function(z) vapply(z, function(zz) {
      x <- sqrt(v) * zz; max(1 - sum(cpn * Fb * exp(-B * x - 0.5 * B^2 * v)), 0)
    }, numeric(1)) * dnorm(z)
    quad <- sch$P0T0 * integrate(payoff, -10, 10, rel.tol = 1e-12, subdivisions = 1000L)$value
    expect_equal(jam, quad, tolerance = 1e-8)
  }
})

test_that("V7: HW1F calibration recovers known (a, sigma)", {
  val <- as.Date("2025-01-02"); disc <- hw_curve()
  q <- data.frame(expiry = c("1Y", "2Y", "5Y"), tenor = c("2Y", "5Y", "5Y"), vol = NA_real_)
  for (r in seq_len(nrow(q))) {
    T0 <- add_tenor(val, q$expiry[r]); Tend <- add_tenor(T0, q$tenor[r])
    sch <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")
    p <- hw1f_payer_swaption_price(disc, val, T0, Tend, sch$F, 0.08, 0.009)
    q$vol[r] <- implied_vol_black(p, sch$A, sch$F, sch$F, day_count_fraction(val, T0, "ACT/365F"))
  }
  cal <- calibrate_hw1f_atm(disc, val, q, a_init = 0.03, sigma_init = 0.012)
  expect_equal(cal$a, 0.08, tolerance = 1e-3)
  expect_equal(cal$sigma, 0.009, tolerance = 1e-3)
})
