context("HW1F trinomial tree and cross-model Bermudan (roadmap D)")

tree_setup <- function() {
  fx <- study_fixture(); P0 <- lmm_discount_function(fx, fx$P0_fix1)
  ex_t <- fx$T_fix[c(5, 9, 13, 17)]; pay_t <- fx$T_pay[c(8, 12, 16, 20)]; tau <- rep(1, 4)
  K <- (P0(ex_t[1]) - P0(5.25)) / sum(P0(pay_t))
  list(fx = fx, P0 = P0, ex_t = ex_t, pay_t = pay_t, tau = tau, K = K)
}

test_that("discount function reproduces the LMM curve", {
  s <- tree_setup()
  expect_equal(s$P0(s$fx$T_pay), s$fx$P0_fix1 / cumprod(1 + s$fx$deltas * s$fx$F0), tolerance = 1e-14)
  expect_equal(s$P0(0), 1)
})

test_that("Jamshidian equals direct Gaussian integration", {
  s <- tree_setup(); a <- 0.05; sg <- 0.01; Te <- s$ex_t[1]
  v <- sg^2 * (1 - exp(-2 * a * Te)) / (2 * a); B <- (1 - exp(-a * (s$pay_t - Te))) / a
  Fb <- s$P0(s$pay_t) / s$P0(Te); cc <- s$K * s$tau; cc[4] <- cc[4] + 1
  g <- function(z) vapply(z, function(x) 1 - sum(cc * Fb * exp(-B * x - 0.5 * B^2 * v)), numeric(1))
  xs <- uniroot(g, c(-1, 1), tol = 1e-15)$root
  direct <- s$P0(Te) * integrate(function(x) g(x) * dnorm(x, 0, sqrt(v)), xs, 12 * sqrt(v), rel.tol = 1e-13)$value
  expect_equal(hw1f_swaption_jamshidian(s$P0, a, sg, Te, s$pay_t, s$tau, s$K), direct, tolerance = 1e-9)
})

test_that("tree reprices bonds exactly and Europeans within 1e-4, converging in steps", {
  s <- tree_setup(); a <- 0.05; sg <- 0.01
  jam <- hw1f_swaption_jamshidian(s$P0, a, sg, s$ex_t[1], s$pay_t, s$tau, s$K)
  err <- c()
  for (spq in c(4L, 16L, 64L)) {
    tr <- hw1f_tree(s$P0, a, sg, 5.25, 0.25 / spq)
    V <- rep(1, length(tr$js)); for (m in (tr$n - 1L):0L) V <- rateslmm:::.hw_tree_back(tr, V, m)
    expect_equal(V[tr$jmax + 1L], s$P0(5.25), tolerance = 1e-13)
    err <- c(err, abs(hw1f_bermudan_tree(tr, s$ex_t[1], s$pay_t, s$tau, s$K) - jam))
  }
  expect_lt(err[3], 1e-5)                  # 64 steps a quarter: < 0.1 bp
  expect_lt(err[3], err[1] / 5)            # converges
  tr <- hw1f_tree(s$P0, a, sg, 5.25, 0.25 / 16)
  eu <- vapply(1:4, function(g) hw1f_bermudan_tree(tr, s$ex_t[g], s$pay_t[g:4], s$tau[g:4], s$K), numeric(1))
  be <- hw1f_bermudan_tree(tr, s$ex_t, s$pay_t, s$tau, s$K)
  expect_gt(be, max(eu))                   # Bermudan dominates each co-terminal European
  expect_gt(be, hw1f_bermudan_tree(tr, s$ex_t[1:2], s$pay_t, s$tau, s$K))   # more exercise dates, more value
})

test_that("HW1F calibration recovers known parameters", {
  s <- tree_setup(); a <- 0.08; sg <- 0.009
  legs <- lapply(1:4, function(g) list(pay_t = s$pay_t[g:4], tau = s$tau[g:4]))
  vol <- vapply(1:4, function(g) {
    l <- legs[[g]]; A <- sum(l$tau * s$P0(l$pay_t)); S <- (s$P0(s$ex_t[g]) - s$P0(5.25)) / A
    implied_vol_black(hw1f_swaption_jamshidian(s$P0, a, sg, s$ex_t[g], l$pay_t, l$tau, S), A, S, S, s$ex_t[g])
  }, numeric(1))
  cal <- calibrate_hw1f_t(s$P0, data.frame(Te = s$ex_t, vol = vol), legs)
  expect_equal(c(cal$a, cal$sigma), c(a, sg), tolerance = 1e-4)
  expect_lt(cal$rmse_bp, 0.01)
})

test_that("co-terminal rescaling hits the target vols exactly", {
  fx <- study_fixture(); rho <- build_correlation(fx$T_fix, 0.5); ex <- c(5L, 9L, 13L, 17L)
  tv <- c(0.21, 0.2, 0.19, 0.185)
  rs <- lmm_coterminal_rescale(fx, ex, 20L, 4L, fx$vol, rho, tv, fx$P0_fix1)
  got <- vapply(seq_along(ex), function(g) { l <- lmm_fixed_leg(ex[g], 20L, fx$deltas, 4L)
    swaption_vol_hw2000(fx, ex[g], 20L, rs$vol, rho, l$idx, l$tau, fx$P0_fix1)$vol }, numeric(1))
  expect_equal(got, tv, tolerance = 1e-9)
  expect_equal(rs$k[1:4], rep(1, 4))
})
