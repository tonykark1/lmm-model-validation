context("LMM engine")

# quarterly tenor structure, first fixing at 3M, upward-sloping forwards
lmm_fixture <- function(N = 12L) {
  T_fix <- 0.25 * seq_len(N)
  list(T_fix = T_fix, T_pay = T_fix + 0.25, deltas = rep(0.25, N),
       F0 = 0.03 + 0.0008 * seq_len(N), P0_fix1 = exp(-0.03 * 0.25))
}

sim_fixture <- function(measure = "terminal", scheme = "pc", vol = 0.2, n_paths = 20000L, seed = 1L, ...) {
  x <- lmm_fixture()
  lmm_simulate(x$F0, x$deltas, x$T_fix, x$T_pay, vol = rep(vol, length(x$F0)), beta = 0.1,
               n_paths = n_paths, steps_per_period = 4L, measure = measure, scheme = scheme,
               antithetic = TRUE, P0_fix1 = x$P0_fix1, seed = seed, ...)
}

test_that("correlation and factor loadings are valid", {
  R <- build_correlation(seq(0.25, 5, by = 0.25), beta = 0.2)
  expect_true(all(diag(R) == 1))
  expect_gt(min(eigen(R, only.values = TRUE)$values), -1e-10)
  fl <- lmm_factor_loadings(R, 3)
  expect_equal(ncol(fl$B), 3L)
  expect_equal(diag(fl$rho), rep(1, nrow(R)), tolerance = 1e-12)
  expect_equal(lmm_factor_loadings(R)$rho, R, tolerance = 1e-10)
})

test_that("every forward is recorded at its fixing date (no NA fixings)", {
  sim <- sim_fixture(n_paths = 200L)
  expect_false(anyNA(sim$fixings))
  expect_false(anyNA(sim$numeraire))
  expect_equal(length(sim$snapshots), length(sim$F0))
})

test_that("tenor structure from a projection curve uses fixing (start) dates", {
  ext <- function(f) read.csv(system.file("extdata", f, package = "rateslmm"))
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ext("ois_example.csv"), val)
  proj <- projection_curve_bootstrap(disc, val, deposits = ext("deposits_3m.csv"), swaps = ext("swaps_3m.csv"))
  tn <- tenor_from_projection(proj$forwards, val)
  expect_true(all(tn$T_fix < tn$T_pay))
  expect_equal(tn$T_fix[-1], tn$T_pay[-length(tn$T_pay)])
  expect_equal(tn$T_fix[1], as.numeric(proj$meta$spot_date - val) / 365)
})

for (meas in c("terminal", "spot")) {
  test_that(sprintf("caplets match Black within 3 SE (%s measure)", meas), {
    sim <- sim_fixture(meas)
    for (i in c(2L, 6L, 12L)) for (mny in c(-0.005, 0, 0.01)) {
      K <- sim$F0[i] + mny
      mc <- price_caplet_mc(sim, i, K)
      bl <- price_caplet_black(sim, i, K, 0.2)
      expect_lt(abs(mc$price - bl), 3 * mc$se + 1e-7, label = sprintf("caplet %d, K=%.4f: |MC-Black|", i, K))
    }
  })
}

test_that("terminal and spot measure give the same caplet prices", {
  a <- sim_fixture("terminal", seed = 11L); b <- sim_fixture("spot", seed = 12L)
  for (i in c(4L, 8L, 12L)) {
    pa <- price_caplet_mc(a, i, a$F0[i]); pb <- price_caplet_mc(b, i, b$F0[i])
    expect_lt(abs(pa$price - pb$price), 3 * sqrt(pa$se^2 + pb$se^2))
  }
})

test_that("a one-period swaption equals the caplet on the same paths", {
  sim <- sim_fixture(n_paths = 2000L)
  for (i in c(3L, 9L)) {
    expect_equal(price_swaption_mc(sim, i, i, 0.032)$price, price_caplet_mc(sim, i, 0.032)$price, tolerance = 1e-12)
  }
})

test_that("deflated bonds are martingales (quick check; full test in test-lmm-martingale)", {
  for (meas in c("terminal", "spot")) {
    sim <- sim_fixture(meas, n_paths = 20000L, seed = 5L)
    N <- length(sim$F0)
    for (k in c(4L, 10L)) {
      j <- N - 1L   # not T_N itself: under the terminal measure that bond is the numeraire
      P <- rateslmm:::.lmm_bonds(sim$snapshots[[k]], sim$deltas, k, N)
      est <- rateslmm:::.lmm_mc_estimate(sim, P[, j - k + 1L] / sim$numeraire[, k])
      expect_gt(est$se, 0)
      expect_lt(abs(est$price - sim$P0_pay[j]), 3 * est$se)
    }
  }
})

test_that("swaption MC is monotone in strike and reduced-factor runs work", {
  sim <- sim_fixture(n_paths = 4000L, n_factors = 2L)
  S0 <- lmm_swap_rate0(sim, 5L, 12L)$S0
  p <- vapply(S0 + c(-0.01, 0, 0.01), function(K) price_swaption_mc(sim, 5L, 12L, K)$price, numeric(1))
  expect_true(all(diff(p) < 0))
})
