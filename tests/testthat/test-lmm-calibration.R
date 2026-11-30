context("abcd vol, caplet stripping and calibration (V3)")

truth <- c(a = 0.02, b = 0.60, c = 1.10, d = 0.14)

quarterly_tenor <- function(N = 40L) {
  T_fix <- 0.25 * seq_len(N) - 0.25 + 2 / 365      # first fixing at spot (2 days)
  list(T_fix = T_fix, T_pay = T_fix + 0.25, deltas = rep(0.25, N),
       F0 = 0.025 + 0.0004 * seq_len(N))
}
dfs <- function(tn) exp(-0.028 * tn$T_pay)

test_that("abcd basics: constant case, scaling, admissible shape", {
  expect_equal(abcd_caplet_vol(c(1, 5), c(0, 0, 1, 0.2)), c(0.2, 0.2), tolerance = 1e-10)
  # with b = 0 and d = 0 the integral has a closed form
  a <- 0.3; cc <- 0.8; T <- 2
  exact <- sqrt(a^2 * (1 - exp(-2 * cc * T)) / (2 * cc) / T)
  expect_equal(abcd_caplet_vol(T, c(a, 0, cc, 0)), exact, tolerance = 1e-9)
  f <- lmm_abcd_vol_fun(truth, c(1, 2), k = c(1, 2))
  expect_equal(f(0.5), c(1, 2) * abcd_vol(c(0.5, 1.5), truth[1], truth[2], truth[3], truth[4]))
  expect_equal(f(1.5)[1], 0)                          # fixed forwards have no vol
})

test_that("V3: stripping recovers piecewise-constant caplet vols exactly", {
  tn <- quarterly_tenor(); P <- dfs(tn)
  mats <- c(1, 2, 3, 5, 7, 10)
  bucket <- findInterval(tn$T_pay - 1 / 52, mats) + 1
  true_vols <- c(0.30, 0.36, 0.34, 0.31, 0.29, 0.27, NA)[bucket]
  true_vols[1] <- NA
  flat <- cap_flat_vols(tn, P, true_vols, mats)
  st <- strip_caplet_vols(tn, P, data.frame(maturity = mats, vol = flat))
  ok <- !is.na(true_vols)
  expect_lt(max(abs(st$vol[ok] - true_vols[ok])), 1e-10)
  # each cap reprices with the stripped vols at its own strike
  K <- attr(st, "strikes")
  for (m in seq_along(mats)) {
    expect_equal(cap_price(tn, P, mats[m], K[m], st$vol), cap_price(tn, P, mats[m], K[m], flat[m]), tolerance = 1e-12)
  }
})

test_that("V3: abcd calibration recovers known parameters", {
  tn <- quarterly_tenor()
  vols <- abcd_caplet_vol(tn$T_fix, truth)
  cal <- calibrate_abcd(tn$T_fix, vols)
  expect_equal(cal$convergence, 0L)
  expect_lt(cal$rmse_bp, 0.01)                        # < 0.01 vol bp
  expect_lt(max(abs(cal$k - 1), na.rm = TRUE), 1e-4)  # < 0.3 vol bp at 30% vol
  expect_equal(unname(cal$par), unname(truth), tolerance = 1e-3)
})

test_that("V3: full chain on the illustrative cap curve: strip, calibrate, simulate, reprice", {
  ext <- function(f) read.csv(system.file("extdata", f, package = "rateslmm"))
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ext("ois_example.csv"), val)
  proj <- projection_curve_bootstrap(disc, val, deposits = ext("deposits_3m.csv"), swaps = ext("swaps_3m.csv"))
  tn <- tenor_from_projection(proj$forwards, val)
  P <- disc$interpolate(tn$ends)
  caps <- ext("cap_vols_illustrative.csv")
  st <- strip_caplet_vols(tn, P, caps)
  expect_true(all(st$vol[-1] > 0.1 & st$vol[-1] < 0.6))
  cal <- calibrate_abcd(tn$T_fix, st$vol)
  expect_equal(cal$convergence, 0L)
  expect_lt(cal$rmse_bp, 300)                         # one abcd shape, piecewise stripped vols
  expect_true(all(abs(cal$k[-1] - 1) < 0.15))
  k <- ifelse(is.na(cal$k), 1, cal$k)
  sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = lmm_abcd_vol_fun(cal$par, tn$T_fix, k),
                      beta = 0.1, n_paths = 20000L, steps_per_period = 4L, antithetic = TRUE, seed = 21L)
  # 4 caplets on the same paths are strongly correlated, so a family limit of 4 SE is used.
  # (Probe over 3 seeds x 2 step sizes: max |z| 3.6 at 2 steps/period, 1.1 at 8.)
  for (i in c(4L, 12L, 20L, 36L)) {
    K <- tn$F0[i]
    mc <- price_caplet_mc(sim, i, K)
    expect_lt(abs(mc$price - price_caplet_black(sim, i, K, st$vol[i])), 4 * mc$se,
              label = sprintf("caplet %d", i))
  }
})
