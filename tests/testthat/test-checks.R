context("Curve and smile sanity checks, ATM vol interpolation")

test_that("DF check allows rising discount factors (negative rates) unless asked", {
  nodes <- data.frame(date = as.Date("2026-01-01") + c(0, 365, 730), df = c(1, 1.004, 1.007), tau = 0:2)
  expect_true(check_no_arbitrage_df(nodes))
  expect_error(check_no_arbitrage_df(nodes, monotone = TRUE), "increased")
  nodes$df[3] <- -0.1
  expect_error(check_no_arbitrage_df(nodes), "positive")
})

test_that("smile convexity check handles unequal strike spacing", {
  K <- c(0.01, 0.015, 0.03, 0.031, 0.06)          # very uneven grid, flat vol: arbitrage-free
  r <- check_smile_noarb(K, rep(0.2, 5), F = 0.03, tau = 2)
  expect_true(r$monotone); expect_true(r$convex)
  v <- c(0.2, 0.2, 0.2, 0.6, 0.2)                 # spike at one strike breaks convexity
  expect_false(check_smile_noarb(K, v, F = 0.03, tau = 2)$convex)
})

test_that("atm_vol interpolates bilinearly and is flat outside the grid", {
  vd <- as.Date("2026-01-02")
  q <- expand.grid(expiry = c("1Y", "3Y"), tenor = c("2Y", "6Y"), stringsAsFactors = FALSE)
  q$vol <- c(0.20, 0.30, 0.24, 0.34)               # vol = 0.15 + 0.05 * expiry + 0.01 * tenor (approx)
  s <- build_atm_surface(q, vd)
  exact <- atm_vol(s, add_tenor(vd, "1Y"), add_tenor(add_tenor(vd, "1Y"), "2Y"))
  expect_equal(exact, 0.20, tolerance = 1e-12)
  mid <- atm_vol(s, add_tenor(vd, "2Y"), add_tenor(add_tenor(vd, "2Y"), "4Y"))
  expect_equal(mid, mean(q$vol), tolerance = 2e-3)  # centre of the grid, up to day-count noise
  expect_equal(atm_vol(s, add_tenor(vd, "10Y"), add_tenor(vd, "40Y")), 0.34, tolerance = 1e-12)
  expect_error(atm_vol(build_atm_surface(q[-4, ], vd), vd + 400, vd + 1200), "full")
})
