context("RFR forward market model and displaced-diffusion LMM")

fm_inputs <- function(F0 = 0.02 + 0.001 * seq_len(12)) {
  N <- length(F0); T_fix <- 0.25 * (seq_len(N) - 1)
  list(N = N, T_fix = T_fix, T_pay = T_fix + 0.25, deltas = rep(0.25, N), F0 = F0)
}
fm_sim <- function(x, ..., n_paths = 40000L, seed = 1L) {
  lmm_simulate(x$F0, x$deltas, x$T_fix, x$T_pay, beta = 0.3, n_paths = n_paths, antithetic = TRUE,
               seed = seed, ...)
}
# z-scores of deflated bonds P(T_k, T_pay_j) / N(T_k) against P(0, T_pay_j)
bond_z <- function(sim) {
  N <- length(sim$F0); z <- c()
  for (k in c(3L, 6L, 9L)) {
    P <- rateslmm:::.lmm_bonds(sim$snapshots[[k]], sim$deltas, k, N)
    for (j in c(k, k + 1L, N - 1L)) {
      est <- rateslmm:::.lmm_mc_estimate(sim, P[, j - k + 1L] / sim$numeraire[, k])
      z <- c(z, (est$price - sim$P0_pay[j]) / est$se)
    }
  }
  z
}

test_that("RFR decay integrates to T_start + delta / 3 over a whole period", {
  g <- rateslmm:::.rfr_decay
  grid <- seq(0, 1.25, by = 0.05)
  v <- sapply(seq_along(grid)[-1], function(m) g(1, 1.25, grid[m - 1], grid[m])^2 * 0.05)
  expect_equal(sum(v), 1 + 0.25 / 3, tolerance = 1e-12)
  expect_equal(rfr_caplet_vol(0.2, 1, 1.25)^2 * 1.25, 0.04 * (1 + 0.25 / 3), tolerance = 1e-14)
  expect_lt(rfr_caplet_vol(0.2, 1, 1.25), 0.2)         # accrual decay lowers the Black vol
})

test_that("RFR model leaves swaptions unchanged (no accrual has started at expiry)", {
  x <- fm_inputs()
  a <- fm_sim(x, vol = rep(0.2, x$N)); b <- fm_sim(x, vol = rep(0.2, x$N), rate = "rfr")
  for (ab in list(c(4L, 12L), c(2L, 8L))) {
    S0 <- lmm_swap_rate0(a, ab[1], ab[2])$S0
    expect_equal(price_swaption_mc(b, ab[1], ab[2], S0)$price, price_swaption_mc(a, ab[1], ab[2], S0)$price,
                 tolerance = 1e-13)
  }
  expect_error(fm_sim(x, vol = rep(0.2, x$N), rate = "rfr", measure = "spot"), "terminal")
})

test_that("RFR caplets match Black with the decayed variance, at every accrual position", {
  x <- fm_inputs()
  for (sch in c("pc", "gz")) {
    sim <- fm_sim(x, vol = rep(0.2, x$N), rate = "rfr", scheme = sch, seed = 3L)
    for (i in c(1L, 2L, 6L, 12L)) {                   # i = 1 starts accruing at time 0
      # First accrual has only 1/12 year of integrated variance time.
      # At 1.25 F a 40k run can have no hits, making its sample SE zero.
      # Exercise both tails at 1.10 F and 0.90 F here and check 1.25 F
      # separately by quadrature under the payment measure below.
      strikes <- if (i == 1L) c(0.8, 0.9, 1, 1.10) else c(0.8, 1, 1.25)
      for (K in x$F0[i] * strikes) {
        mc <- price_caplet_mc(sim, i, K)
        expect_lt(abs(mc$price - price_caplet_black(sim, i, K, 0.2)), 3.5 * mc$se)
      }
    }
  }
})

test_that("RFR: compounded rates and bonds are martingales under the terminal measure", {
  x <- fm_inputs()
  vol_fun <- function(t) 0.12 + 0.1 * exp(-0.5 * pmax(x$T_pay - t, 0))   # time-dependent
  sim <- fm_sim(x, vol = vol_fun, rate = "rfr", seed = 5L)
  z <- bond_z(sim)
  expect_lt(max(abs(z)), 3.5)
  # swaplet paid at T_pay_i on the compounded rate is worth P(0, T_pay_i) delta F0_i
  for (i in c(1L, 4L, 8L, 12L)) {
    num <- if (i < x$N) sim$numeraire[, i + 1L] else sim$numeraire_end
    est <- rateslmm:::.lmm_mc_estimate(sim, x$deltas[i] * sim$settled[, i] / num)
    expect_lt(abs(est$price - sim$P0_pay[i] * x$deltas[i] * x$F0[i]), 3.5 * est$se)
  }
})

test_that("shift = 0 reproduces the unshifted LMM exactly", {
  x <- fm_inputs()
  a <- fm_sim(x, vol = rep(0.2, x$N), n_paths = 4000L); b <- fm_sim(x, vol = rep(0.2, x$N), n_paths = 4000L, shift = 0)
  expect_identical(a$snapshots, b$snapshots)
  expect_error(fm_sim(x, vol = rep(0.2, x$N), shift = 0.01, scheme = "gz"), "without shift")
})

test_that("displaced diffusion handles negative forwards (caplets, martingales, measures)", {
  x <- fm_inputs(F0 = -0.004 + 0.0008 * seq_len(12)); s <- 0.02
  expect_error(fm_sim(x, vol = rep(0.15, x$N), shift = 0.003), "above -shift")
  ta <- fm_sim(x, vol = rep(0.15, x$N), shift = s, seed = 7L)
  sp <- fm_sim(x, vol = rep(0.15, x$N), shift = s, seed = 8L, measure = "spot")
  for (i in c(2L, 6L, 12L)) for (K in c(-0.005, 0, 0.004)) {
    mc <- price_caplet_mc(ta, i, K)
    expect_lt(abs(mc$price - price_caplet_black(ta, i, K, 0.15)), 3.5 * mc$se + 1e-8)  # 1e-8 = 0.0001 bp floor for deep OTM strikes
  }
  expect_lt(max(abs(bond_z(ta))), 3.5); expect_lt(max(abs(bond_z(sp))), 3.5)
  S0 <- lmm_swap_rate0(ta, 4, 12)$S0
  p1 <- price_swaption_mc(ta, 4, 12, S0); p2 <- price_swaption_mc(sp, 4, 12, S0)
  expect_lt(abs(p1$price - p2$price), 3 * sqrt(p1$se^2 + p2$se^2))
  expect_gt(mean(ta$snapshots[[12]][, 12] < 0), 0.1)  # negative rates really occur
})

test_that("normal vol -> shifted Black vol -> price -> normal vol round trip", {
  for (F in c(-0.004, 0.001, 0.02)) for (T in c(0.5, 5)) {
    v <- normal_to_shifted_vol(0.0065, F, T, shift = 0.02)
    back <- implied_vol_bachelier(black_price(F + 0.02, F + 0.02, v, T), F, F, T)
    expect_equal(back, 0.0065, tolerance = 1e-10)
  }
})

test_that("first accrual deep OTM caplet agrees with independent payoff integration", {
  x <- fm_inputs()
  sim <- fm_sim(x, vol = rep(0.2, x$N), rate = "rfr", n_paths = 100L)
  F <- x$F0[1]; d <- x$deltas[1]; K <- 1.25 * F
  # Integral of squared linear decay from 0 to d equals d/3.
  sdlog <- 0.2 * sqrt(d / 3)
  z0 <- (log(K / F) + sdlog^2 / 2) / sdlog
  expected <- d / (1 + d * F) * integrate(function(z)
    (F * exp(sdlog * z - sdlog^2 / 2) - K) * dnorm(z),
    z0, Inf, abs.tol = 1e-17, rel.tol = 1e-10)$value
  expect_gt(expected, 0)
  expect_lt(abs(price_caplet_black(sim, 1L, K, 0.2) / expected - 1), 1e-8)
})
