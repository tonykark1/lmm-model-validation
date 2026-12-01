context("Glasserman-Zhao scheme and Hull-White (2000) approximation (roadmap B)")

gz_inputs <- function(N = 20L) {
  T_fix <- 0.25 * seq_len(N)
  list(F0 = 0.03 + 0.001 * seq_len(N), d = rep(0.25, N), T_fix = T_fix, T_pay = T_fix + 0.25, N = N)
}

test_that("GZ with one forward is the exact lognormal martingale step", {
  a <- lmm_simulate(0.03, 0.25, 1, 1.25, vol = 0.2, n_paths = 1000L, steps_per_period = 3L, scheme = "gz", seed = 1L)
  b <- lmm_simulate(0.03, 0.25, 1, 1.25, vol = 0.2, n_paths = 1000L, steps_per_period = 3L, scheme = "euler", seed = 1L)
  expect_equal(a$fixings, b$fixings, tolerance = 1e-12)   # terminal forward has zero drift: both schemes coincide
  expect_error(lmm_simulate(0.03, 0.25, 1, 1.25, vol = 0.2, n_paths = 10L, scheme = "gz", measure = "spot"))
})

test_that("GZ keeps deflated bonds martingale at one step per period (40% vol)", {
  x <- gz_inputs()
  sim <- lmm_simulate(x$F0, x$d, x$T_fix, x$T_pay, vol = rep(0.4, x$N), beta = 0.05, n_paths = 20000L,
                      steps_per_period = 1L, scheme = "gz", antithetic = TRUE, seed = 4L)
  z <- c()
  for (k in c(4L, 8L, 12L, 16L)) {
    P <- rateslmm:::.lmm_bonds(sim$snapshots[[k]], sim$deltas, k, x$N)
    for (j in c(k, k + 2L, x$N - 1L)) {
      est <- rateslmm:::.lmm_mc_estimate(sim, P[, j - k + 1L] / sim$numeraire[, k])
      z <- c(z, (est$price - sim$P0_pay[j]) / est$se)
    }
  }
  expect_lt(max(abs(z)), 3.5)
  expect_true(all(sim$fixings > 0))
})

test_that("GZ agrees with predictor-corrector and Black at fine steps", {
  x <- gz_inputs()
  sim <- lmm_simulate(x$F0, x$d, x$T_fix, x$T_pay, vol = rep(0.2, x$N), n_paths = 20000L, steps_per_period = 4L,
                      scheme = "gz", antithetic = TRUE, seed = 5L)
  for (i in c(4L, 12L, 20L)) {
    mc <- price_caplet_mc(sim, i, x$F0[i])
    expect_lt(abs(mc$price - price_caplet_black(sim, i, x$F0[i], 0.2)), 3.5 * mc$se)
  }
})

test_that("Hull-White 2000: one period = caplet vol; close to Rebonato; within 0.5 vol pt of MC", {
  x <- gz_inputs(24L)
  tn <- list(T_fix = x$T_fix, T_pay = x$T_pay, deltas = x$d, F0 = x$F0)
  rho <- build_correlation(tn$T_fix, 0.1)
  vol <- rep(0.2, 24)
  expect_equal(swaption_vol_hw2000(tn, 6L, 6L, vol, rho)$vol, 0.2, tolerance = 1e-8)
  h <- swaption_vol_hw2000(tn, 4L, 19L, vol, rho); r <- rebonato_swaption_vol(tn, 4L, 19L, vol, rho)
  expect_lt(abs(h$vol - r$vol), 0.002)              # the two approximations differ by < 20 vol bp here
  expect_equal(sum(h$z), 1, tolerance = 0.01)       # normalised sensitivities sum to ~1
  sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vol, rho = rho, n_paths = 20000L,
                      steps_per_period = 2L, antithetic = TRUE, seed = 6L)
  mc <- price_swaption_mc(sim, 4L, 19L, h$S0)
  mv <- implied_vol_black(mc$price, h$A0, h$S0, h$S0, tn$T_fix[4])
  expect_lt(abs(mv - h$vol), 0.005)
})

test_that("the Rebonato-HW2000 difference comes from the fixed-leg convention", {
  x <- gz_inputs(40L)
  tn <- list(T_fix = x$T_fix, T_pay = x$T_pay, deltas = x$d, F0 = rep(0.03, 40))   # flat curve isolates the leg effect
  rho <- build_correlation(tn$T_fix, 0.1); vol <- rep(0.2, 40)
  for (ab in list(c(5L, 8L), c(5L, 24L))) {
    q <- lmm_fixed_leg(ab[1], ab[2], tn$deltas, 1L); y <- lmm_fixed_leg(ab[1], ab[2], tn$deltas, 4L)
    gap_q <- swaption_vol_hw2000(tn, ab[1], ab[2], vol, rho, q$idx, q$tau)$vol - rebonato_swaption_vol(tn, ab[1], ab[2], vol, rho, q$idx, q$tau)$vol
    gap_y <- swaption_vol_hw2000(tn, ab[1], ab[2], vol, rho, y$idx, y$tau)$vol - rebonato_swaption_vol(tn, ab[1], ab[2], vol, rho, y$idx, y$tau)$vol
    expect_lt(abs(gap_q), 1e-5)          # matching legs, flat curve: the formulas coincide
    expect_gt(gap_y, 0.0012)             # annual fixed vs quarterly float: HW2000 clearly higher
  }
})
