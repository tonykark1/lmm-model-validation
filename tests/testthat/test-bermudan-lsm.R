context("Bermudan swaption LSM")

berm_sim <- function() {
  N <- 20L
  T_fix <- 0.25 * seq_len(N)
  lmm_simulate(F0 = rep(0.03, N), deltas = rep(0.25, N), T_fix = T_fix, T_pay = T_fix + 0.25,
               vol = rep(0.2, N), beta = 0.1, n_paths = 20000L, steps_per_period = 2L,
               antithetic = TRUE, P0_fix1 = exp(-0.03 * 0.25), seed = 42L)
}

test_that("Bermudan >= every co-terminal European and is monotone in strike", {
  sim <- berm_sim()
  b <- 20L; ex_idx <- seq(5L, 17L, by = 4L)     # annual exercise into the co-terminal swap
  K <- lmm_swap_rate0(sim, 5L, b, lmm_fixed_leg(5L, b, sim$deltas, 4L)$idx,
                      lmm_fixed_leg(5L, b, sim$deltas, 4L)$tau)$S0
  berm <- price_bermudan_lsm(sim, ex_idx, b, K, m = 4L)
  euro <- vapply(ex_idx, function(e) {
    leg <- lmm_fixed_leg(e, b, sim$deltas, 4L)
    price_swaption_mc(sim, e, b, K, leg$idx, leg$tau)$price
  }, numeric(1))
  expect_gt(berm$price, max(euro) - 2 * berm$se)
  expect_lt(berm$price, sum(euro))               # crude upper bound
  p <- vapply(K + c(-0.005, 0, 0.005), function(k) price_bermudan_lsm(sim, ex_idx, b, k, m = 4L)$price, numeric(1))
  expect_true(all(diff(p) < 0))
})

test_that("Bermudan with one exercise date equals the European", {
  sim <- berm_sim()
  leg <- lmm_fixed_leg(9L, 20L, sim$deltas, 4L)
  K <- 0.031
  expect_equal(price_bermudan_lsm(sim, 9L, 20L, K, m = 4L)$price,
               price_swaption_mc(sim, 9L, 20L, K, leg$idx, leg$tau)$price, tolerance = 1e-12)
})

test_that("V8: Andersen-Broadie upper bound brackets the price with a small gap", {
  r <- study_bermudan_bounds(n_paths = 10000L, n_outer = 40L, n_inner = 200L)
  tb <- setNames(r$table$price_bp, r$table$estimate)
  se <- setNames(r$table$se_bp, r$table$estimate)
  expect_gt(tb[["Andersen-Broadie upper bound"]], tb[["LSM out-of-sample (lower bound)"]] - 1e-9)
  expect_gt(tb[["duality gap"]], -3 * se[["duality gap"]])          # gap is non-negative up to noise
  expect_lt(tb[["duality gap"]], 0.05 * tb[["LSM out-of-sample (lower bound)"]])
  expect_gt(tb[["LSM out-of-sample (lower bound)"]], tb[["max co-terminal European"]])
})

test_that("a fitted LSM policy can be re-applied to fresh paths", {
  sim <- berm_sim()
  fit <- price_bermudan_lsm(sim, c(5L, 9L, 13L, 17L), 20L, 0.031, m = 4L)
  again <- price_bermudan_lsm(sim, c(5L, 9L, 13L, 17L), 20L, 0.031, m = 4L, policy = fit$policy)
  expect_equal(again$price, fit$price, tolerance = 1e-12)   # same paths + same policy = same price
})
