context("HW1F swaption and calibration")


test_that("ZCB option reduces to intrinsic for zero vol", {
  val <- as.Date("2025-01-02")
  # flat discount for simplicity
  ois <- data.frame(tenor=c("1Y","2Y"), rate=c(0.03,0.03))
  disc <- ois_bootstrap(ois, val, fixed_leg_freq="1M", spot_lag=2L)
  P0T0 <- disc$interpolate(add_tenor(val, "1Y"))
  P0Ti <- disc$interpolate(add_tenor(val, "2Y"))
  Kb <- P0Ti/P0T0
  p0 <- hw1f_zcb_option(P0T0, P0Ti, Kb, a=0.05, sigma=1e-9, valuation_date=val, T0=add_tenor(val,"1Y"), Ti=add_tenor(val,"2Y"), call=TRUE)
  expect_true(abs(p0) < 1e-8)
})

test_that("Payer ATM swaption implied vol is finite and positive", {
  val <- as.Date("2025-01-02")
  ois <- data.frame(
    tenor = c("1M","3M","6M","9M","1Y","2Y","3Y","5Y","7Y","10Y"),
    rate  = c(0.0280,0.0290,0.0305,0.0315,0.0320,0.0330,0.0340,0.0350,0.0355,0.0360)
  )
  disc <- ois_bootstrap(ois, val, fixed_leg_freq="1M", spot_lag=2L)
  T0 <- add_tenor(val, "2Y")
  Tend <- add_tenor(T0, "5Y")
  sch <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")
  A <- sch$A; F <- sch$F; K <- F
  price <- hw1f_payer_swaption_price(disc, val, T0, Tend, K, a=0.03, sigma=0.01, fixed_leg_dcc="30E/360", fixed_leg_freq="1Y")
  tau <- day_count_fraction(val, T0, "ACT/365F")
  vol_imp <- implied_vol_black(price, A, F, K, tau)
  expect_true(is.finite(vol_imp) && vol_imp > 0)
})
