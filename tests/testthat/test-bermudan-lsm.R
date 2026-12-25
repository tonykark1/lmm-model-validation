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

ends_sim <- function(seed, beta = 1, n = 20000L) {
  N <- 20L; T_fix <- 0.25 * seq_len(N)
  lmm_simulate(F0 = rep(0.03, N), deltas = rep(0.25, N), T_fix = T_fix, T_pay = T_fix + 0.25,
               vol = rep(0.2, N), beta = beta, n_paths = n, steps_per_period = 2L,
               antithetic = TRUE, P0_fix1 = exp(-0.03 * 0.25), seed = seed)
}
ex4 <- c(5L, 9L, 13L, 17L)

test_that("the default exercise rule is the swap-rate cubic", {
  sim <- berm_sim()
  a <- price_bermudan_lsm(sim, ex4, 20L, 0.031, m = 4L)
  expect_identical(a, price_bermudan_lsm(sim, ex4, 20L, 0.031, m = 4L, rule = "swap"))
  old <- a$policy; old$rule <- NULL                       # policies saved before the option existed
  expect_equal(price_bermudan_lsm(sim, ex4, 20L, 0.031, m = 4L, policy = old)$price, a$price, tolerance = 1e-12)
})

test_that("the ends regression matches lm() without a penalty and the normal equations with one", {
  sim <- ends_sim(1L); e <- 13L                           # one step before the last date, so y is the last payoff
  st <- .berm_state(sim$snapshots[[e]], sim$numeraire[, e], sim$deltas, e, 20L, 0.03, 4L)
  last <- .berm_state(sim$snapshots[[17L]], sim$numeraire[, 17L], sim$deltas, 17L, 20L, 0.03, 4L)$ex
  i <- which(st$ex > 0); s <- st$S[i]; u <- sim$snapshots[[e]][i, 13L]; v <- sim$snapshots[[e]][i, 20L]; y <- last[i]
  pol <- price_bermudan_lsm(sim, c(e, 17L), 20L, 0.03, m = 4L, rule = "ends", ridge = 0)$policy
  ref <- stats::lm(y ~ poly(s, 3) + u + v + I(u * s) + I(v * s) + I(u^2) + I(u * v) + I(v^2), tol = 1e-14)
  expect_equal(.berm_continuation(pol, "13", st, i), unname(stats::fitted(ref)), tolerance = 1e-6)

  z <- scale(cbind(s, u, v)); X <- cbind(1, z[, 1], z[, 1]^2, z[, 1]^3, z[, 2], z[, 3], z[, 1] * z[, 2],
                                         z[, 1] * z[, 3], z[, 2]^2, z[, 2] * z[, 3], z[, 3]^2)
  pen <- 0.01 * length(i) * diag(c(0, rep(1, 10)))
  pol <- price_bermudan_lsm(sim, c(e, 17L), 20L, 0.03, m = 4L, rule = "ends", ridge = 0.01)$policy
  expect_equal(pol$coef[["13"]], as.numeric(solve(crossprod(X) + pen, crossprod(X, y))), tolerance = 1e-8)
})

test_that("the ends rule is worth more on fresh paths when forwards decorrelate", {
  fit <- ends_sim(11L); fresh <- ends_sim(12L)
  p <- lapply(c(swap = "swap", ends = "ends"), function(r) {
    pol <- price_bermudan_lsm(fit, ex4, 20L, 0.03, m = 4L, rule = r)$policy
    price_bermudan_lsm(fresh, ex4, 20L, 0.03, m = 4L, policy = pol)
  })
  expect_gt(p$ends$price - p$swap$price, 2 * p$swap$se)   # conservative: the two prices share their paths
})

test_that("an ends policy can be re-applied and brackets its upper bound", {
  sim <- ends_sim(21L)
  fit <- price_bermudan_lsm(sim, ex4, 20L, 0.03, m = 4L, rule = "ends")
  expect_equal(price_bermudan_lsm(sim, ex4, 20L, 0.03, m = 4L, policy = fit$policy)$price, fit$price, tolerance = 1e-12)
  expect_error(price_bermudan_lsm(sim, ex4, 20L, 0.03, m = 4L, policy = fit$policy, rule = "swap"), "differs")
  low <- price_bermudan_lsm(ends_sim(22L), ex4, 20L, 0.03, m = 4L, policy = fit$policy)
  outer <- ends_sim(23L, n = 40L)
  up <- bermudan_upper_bound_ab(outer, fit$policy, low$price, n_outer = 40L, n_inner = 200L, vol = rep(0.2, 20L))
  expect_gt(up$gap, -3 * up$gap_se)
  expect_lt(up$gap, 0.1 * low$price)
})

test_that("the ends rule handles one date, rare exercise and bad penalties", {
  sim <- berm_sim(); leg <- lmm_fixed_leg(9L, 20L, sim$deltas, 4L)
  expect_equal(price_bermudan_lsm(sim, 9L, 20L, 0.031, m = 4L, rule = "ends")$price,
               price_swaption_mc(sim, 9L, 20L, 0.031, leg$idx, leg$tau)$price, tolerance = 1e-12)
  far <- price_bermudan_lsm(sim, ex4, 20L, 0.09, m = 4L, rule = "ends")
  expect_true(is.finite(far$price) && far$price >= 0)
  for (bad in list(-1, NA_real_, c(1, 2), "a")) expect_error(price_bermudan_lsm(sim, ex4, 20L, 0.03, m = 4L, rule = "ends", ridge = bad), "ridge")
})
