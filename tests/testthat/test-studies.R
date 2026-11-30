context("Monte Carlo validation studies (V5, small scale)")

test_that("V5: standard error falls like 1/sqrt(N)", {
  cv <- study_convergence(ns = c(1000, 4000, 16000))
  slope <- unname(coef(lm(log(cv$se) ~ log(cv$n_paths)))[2])
  expect_gt(slope, -0.65); expect_lt(slope, -0.35)
  expect_true(all(abs(cv$price - cv$black) < 4 * cv$se))
})

test_that("V5: antithetic variates reduce variance", {
  av <- study_antithetic(n_paths = 4000L, n_seeds = 2L)
  expect_true(all(av$ratio > 1))
})

test_that("V5: interval coverage is plausible over seeds (smoke test; full run is overnight)", {
  cov <- study_coverage(n_seeds = 12L, n_paths = 2000L, caplets = c(4L, 12L))
  expect_equal(dim(cov$z), c(12L, 2L))
  expect_true(all(cov$coverage >= 0.75))
})

test_that("Rebonato gap study runs for both accrual variants (smoke test; full run is overnight)", {
  for (acc in c("act360", "time")) {
    g <- study_rebonato_gap(n_batches = 1L, n_paths = 2000L, expiries = 1:2, tenors = 1:2, accrual = acc)
    expect_equal(nrow(g), 4L)
    expect_true(all(is.finite(g$diff_bp) & g$se_bp > 0))
  }
})

test_that("V5: time-step study returns pooled bias per scheme and step", {
  ts <- study_timestep(steps = c(1L, 4L), n_paths = 4000L, n_batches = 1L)
  expect_equal(nrow(ts), 4L)
  expect_true(all(is.finite(ts$bias_bp) & ts$se_bp > 0))
})
