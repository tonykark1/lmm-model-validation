context("Projection curve (multi-curve)")


test_that("3M projection curve calibrates to par swaps", {
  # OIS curve
  ois <- data.frame(
    tenor = c("1M","3M","6M","9M","1Y","2Y","3Y","5Y","7Y","10Y"),
    rate  = c(0.0280,0.0290,0.0305,0.0315,0.0320,0.0330,0.0340,0.0350,0.0355,0.0360)
  )
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ois, valuation_date=val, fixed_leg_freq="1M", spot_lag=2L)

  # 3M instruments
  dep <- data.frame(tenor="3M", rate=0.0310)
  swp <- data.frame(
    tenor = c("1Y","2Y","3Y","5Y","7Y","10Y"),
    rate  = c(0.0325,0.0340,0.0350,0.0360,0.0365,0.0370)
  )

  proj <- projection_curve_bootstrap(disc, valuation_date=val,
                                     float_freq="3M", float_dcc="ACT/360",
                                     deposits=dep, swaps=swp,
                                     fixed_leg_freq="1Y", fixed_leg_dcc="30E/360", spot_lag=2L)
  # Check par equality
  spot <- proj$meta$spot_date
  mats <- as.Date(vapply(swp$tenor, function(x) add_tenor(spot, x), spot))
  mdl <- vapply(mats, proj$par_swap, numeric(1))
  expect_lt(max(abs(mdl - swp$rate)), 1e-12)
})

test_that("6M projection curve calibrates and forwards are finite", {
  ois <- data.frame(
    tenor = c("1M","3M","6M","9M","1Y","2Y","3Y","5Y"),
    rate  = c(0.0280,0.0290,0.0305,0.0315,0.0320,0.0330,0.0340,0.0350)
  )
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ois, valuation_date=val, fixed_leg_freq="1M", spot_lag=2L)

  dep <- data.frame(tenor="6M", rate=0.0315)
  swp <- data.frame(tenor=c("1Y","2Y","3Y","5Y"), rate=c(0.0328,0.0342,0.0352,0.0362))

  proj <- projection_curve_bootstrap(disc, valuation_date=val, float_freq="6M",
                                     deposits=dep, swaps=swp,
                                     fixed_leg_freq="1Y", fixed_leg_dcc="30E/360", spot_lag=2L)

  expect_true(all(is.finite(proj$forwards$F)))
  spot <- proj$meta$spot_date
  mats <- as.Date(vapply(swp$tenor, function(x) add_tenor(spot, x), spot))
  mdl <- vapply(mats, proj$par_swap, numeric(1))
  expect_lt(max(abs(mdl - swp$rate)), 1e-12)
})
