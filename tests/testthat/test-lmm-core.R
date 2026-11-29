context("LMM core and caplet pricing")


test_that("Correlation is SPD and bounded", {
  times <- seq(0.25, 5.0, by=0.25)
  R <- build_correlation(times, beta=0.2)
  expect_true(all(diag(R) == 1))
  ev <- eigen(R, only.values = TRUE)$values
  expect_true(min(ev) > -1e-8)
})

test_that("Caplet MC approximates Black price in flat vol/curve case", {
  # Flat setup
  val <- as.Date("2025-01-02")
  ois <- data.frame(tenor=c("1Y","2Y","3Y","5Y"), rate=c(0.03,0.03,0.03,0.03))
  disc <- ois_bootstrap(ois, val, fixed_leg_freq="1M", spot_lag=2L)
  # Projection: build synthetic forwards at 3M frequency, flat F=3.5%
  spot <- disc$meta$spot_date
  # build 8 periods of 3M
  starts <- rep(NA, 8); ends <- rep(NA, 8); alphas <- rep(0.25, 8); F0 <- rep(0.035, 8)
  starts[1] <- spot; ends[1] <- add_tenor(spot, "3M")
  for (i in 2:8) { starts[i] <- ends[i-1]; ends[i] <- add_tenor(starts[i], "3M") }
  proj <- data.frame(start=starts, end=ends, alpha=alphas, F=F0)
  tenor <- tenor_from_projection(proj, val)
  # LMM vol flat 20%
  vol <- rep(0.20, length(tenor$F0))
  sim <- lmm_simulate(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=vol, beta=0.0, n_paths=4000L, n_steps_per_period=8L)
  i <- 4 # mid caplet
  K <- tenor$F0[i]
  pay_date <- tenor$ends[i]
  mc <- price_caplet_mc(sim, i, K, disc, pay_date)
  # Black price with same vol
  tau <- tenor$T[i]
  s <- vol[i] * sqrt(tau)
  d1 <- (0.5*s*s)/s
  d2 <- d1 - s
  F <- tenor$F0[i]
  black <- disc$interpolate(pay_date) * tenor$deltas[i] * (F * pnorm(d1) - K * pnorm(d2))
  expect_lt(abs(mc - black)/black, 0.15)  # within 15% in MC
})
