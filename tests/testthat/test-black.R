context("Black and Bachelier pricing (V2)")

test_that("put-call parity: Black and Bachelier", {
  F <- 0.031; T <- 2.5
  for (K in c(0.02, 0.03, 0.045)) {
    expect_equal(black_price(F, K, 0.25, T, TRUE) - black_price(F, K, 0.25, T, FALSE), F - K, tolerance = 1e-12)
    expect_equal(bachelier_price(F, K, 0.009, T, TRUE) - bachelier_price(F, K, 0.009, T, FALSE), F - K, tolerance = 1e-12)
  }
  # Bachelier also works with negative forwards and strikes
  expect_equal(bachelier_price(-0.002, -0.001, 0.006, 1, TRUE) - bachelier_price(-0.002, -0.001, 0.006, 1, FALSE),
               -0.001, tolerance = 1e-12)
})

test_that("closed-form ATM values and limits", {
  s <- 0.2
  expect_equal(black_price(0.03, 0.03, 0.2, 1), 0.03 * (2 * pnorm(s / 2) - 1), tolerance = 1e-14)
  expect_equal(bachelier_price(0.03, 0.03, 0.01, 4), 0.01 * 2 / sqrt(2 * pi), tolerance = 1e-14)
  expect_equal(black_price(0.04, 0.03, 0, 1), 0.01)
  # short expiry ATM: Black ~ Bachelier with normal vol = sigma * F
  expect_equal(black_price(0.03, 0.03, 0.2, 0.01), bachelier_price(0.03, 0.03, 0.2 * 0.03, 0.01), tolerance = 1e-4)
})

test_that("implied Black vol round-trips to 1e-10 and is NA outside the range", {
  A <- 4.2; tau <- 3
  for (K in c(0.02, 0.03, 0.05)) for (v in c(0.05, 0.2, 0.8)) {
    p <- black_swaption_price(A, 0.03, K, v, tau)
    expect_lt(abs(implied_vol_black(p, A, 0.03, K, tau) - v), 1e-10)
  }
  expect_true(is.na(implied_vol_black(-1, A, 0.03, 0.03, tau)))
  expect_true(is.na(implied_vol_black(A * 0.03 * 2, A, 0.03, 0.03, tau)))
})
