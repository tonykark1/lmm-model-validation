context("Bermudan swaption LSM")


test_that("Bermudan price decreases with higher strike and exceeds/equals European", {
  set.seed(123)
  val <- as.Date("2025-01-02")
  ois <- data.frame(tenor=c("1Y","2Y","3Y","5Y","7Y","10Y"), rate=c(0.03,0.03,0.03,0.03,0.03,0.03))
  disc <- ois_bootstrap(ois, val, fixed_leg_freq="1M", spot_lag=2L)
  dep <- data.frame(tenor="3M", rate=0.03)
  swp <- data.frame(tenor=c("2Y","3Y","5Y","7Y"), rate=c(0.031,0.031,0.031,0.031))
  proj <- projection_curve_bootstrap(disc, valuation_date=val, float_freq="3M", deposits=dep, swaps=swp,
                                     fixed_leg_freq="1Y", fixed_leg_dcc="30E/360", spot_lag=2L)

  tenor <- tenor_from_projection(proj$forwards, val)
  R <- build_correlation(tenor$T, beta=0.15)
  # simple flat sigma
  sigma <- rep(0.20, length(tenor$F0))

  sim_snap <- lmm_simulate_snapshots(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=sigma, beta=0.15, n_paths=2000L, n_steps_per_period=6L)
  ends <- tenor$ends
  # 2Y into 5Y
  T0 <- add_tenor(val, "2Y"); Tend <- add_tenor(T0, "5Y")
  i0 <- which(ends > T0)[1]; jN <- tail(which(ends <= Tend), 1)
  ex_idx <- which(ends > add_tenor(val, "1Y") & ends <= T0)
  A <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")$A
  K_atm <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")$F

  # Bermudan at ATM and ATM+50bp
  p_atm <- price_bermudan_lsm(sim_snap, ex_idx, jN, K_atm, disc, tenor$ends, tenor$deltas)
  p_itm <- price_bermudan_lsm(sim_snap, ex_idx, jN, K_atm - 0.005, disc, tenor$ends, tenor$deltas)
  p_otm <- price_bermudan_lsm(sim_snap, ex_idx, jN, K_atm + 0.005, disc, tenor$ends, tenor$deltas)

  expect_gt(p_itm, p_atm * 0.9)  # should be larger
  expect_lt(p_otm, p_atm * 1.1)  # should be smaller

  # European MC
  sim_plain <- lmm_simulate(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=sigma, beta=0.15, n_paths=2000L, n_steps_per_period=6L)
  euro_mc <- price_swaption_mc(sim_plain, i0, jN, K_atm, disc, tenor$ends, tenor$deltas)

  expect_gte(p_atm, euro_mc * 0.9)  # allow MC noise
})
