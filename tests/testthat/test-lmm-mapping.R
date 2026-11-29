context("Rebonato mapping: LMM sigma calibration to ATM vols")


test_that("Calibration matches target ATM vols in synthetic grid", {
  # curves
  val <- as.Date("2025-01-02")
  ois <- data.frame(tenor=c("1Y","2Y","3Y","5Y","7Y","10Y"), rate=c(0.03,0.03,0.03,0.03,0.03,0.03))
  disc <- ois_bootstrap(ois, val, fixed_leg_freq="1M", spot_lag=2L)

  dep <- data.frame(tenor="3M", rate=0.03)
  swp <- data.frame(tenor=c("2Y","3Y","5Y","7Y"), rate=c(0.031,0.031,0.031,0.031))
  proj <- projection_curve_bootstrap(disc, valuation_date=val, float_freq="3M", deposits=dep, swaps=swp,
                                     fixed_leg_freq="1Y", fixed_leg_dcc="30E/360", spot_lag=2L)

  tenor <- tenor_from_projection(proj$forwards, val)
  R <- build_correlation(tenor$T, beta=0.15)

  # synthetic sigma and resulting ATM vols for 1Yx3Y, 2Yx3Y
  sigma_true <- rep(0.20, length(tenor$F0))
  # build nodes
  node_map <- build_swaption_grid_indices(proj$forwards, val, expiries=c("1Y","2Y"), tenors=c("3Y"))
  # compute target vols via Rebonato using sigma_true
  node_map$atm_vol <- NA_real_
  for (k in 1:nrow(node_map)) {
    i0 <- node_map$i0[k]; jN <- node_map$jN[k]
    T0 <- node_map$expiry_date[k]; Tend <- node_map$end_date[k]
    sch <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")
    A <- sch$A
    v <- rebonato_swaption_atm_vol(i0, jN, tenor$F0, tenor$deltas, tenor$ends, disc, A, sigma_true, R, tau_expiry = day_count_fraction(val, T0, "ACT/365F"))
    node_map$atm_vol[k] <- v
  }

  # calibrate
  cal <- calibrate_lmm_sigma_to_atm(node_map, tenor, disc, R, init_sigma = rep(0.15, length(tenor$F0)), lambda_smooth=1e-6)
  # check closeness of modeled vols to targets
  # recompute vols using calibrated sigma
  vols_model <- c()
  for (k in 1:nrow(node_map)) {
    i0 <- node_map$i0[k]; jN <- node_map$jN[k]
    T0 <- node_map$expiry_date[k]; Tend <- node_map$end_date[k]
    A <- swap_annuity_and_forward(disc, val, T0, Tend, "30E/360", "1Y")$A
    v <- rebonato_swaption_atm_vol(i0, jN, tenor$F0, tenor$deltas, tenor$ends, disc, A, cal$sigma, R, tau_expiry = day_count_fraction(val, T0, "ACT/365F"))
    vols_model <- c(vols_model, v)
  }
  expect_lt(max(abs(vols_model - node_map$atm_vol)), 5e-3) # within 50bp vol
})
