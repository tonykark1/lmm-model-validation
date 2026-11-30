context("LMM martingale and measure checks (V4)")

# 5y quarterly structure, humped vols, decorrelated forwards: a non-trivial drift
mart_inputs <- function() {
  N <- 20L; T_fix <- 0.25 * seq_len(N)
  vol_fun <- function(t) {               # abcd-shaped, time-dependent
    tau <- pmax(T_fix - t, 0)
    (0.05 + 0.4 * tau) * exp(-0.6 * tau) + 0.12
  }
  list(N = N, T_fix = T_fix, T_pay = T_fix + 0.25, deltas = rep(0.25, N),
       F0 = 0.025 + 0.001 * seq_len(N), vol = vol_fun, P0_fix1 = exp(-0.025 * 0.25))
}

mart_sim <- function(measure, scheme, seed, n_paths = 20000L) {
  x <- mart_inputs()
  lmm_simulate(x$F0, x$deltas, x$T_fix, x$T_pay, vol = x$vol, beta = 0.3, n_paths = n_paths,
               steps_per_period = 3L, measure = measure, scheme = scheme, antithetic = TRUE,
               P0_fix1 = x$P0_fix1, seed = seed)
}

# z-scores of E[P(T_k, T_pay_j) / N(T_k)] * N0 - P(0, T_pay_j) over a grid of (k, j)
martingale_z <- function(sim) {
  N <- length(sim$F0); out <- c()
  for (k in c(2L, 6L, 10L, 14L, 18L)) {
    P <- rateslmm:::.lmm_bonds(sim$snapshots[[k]], sim$deltas, k, N)
    for (j in unique(c(k, k + 2L, N - 1L))) {
      if (j > N - 1L && sim$measure == "terminal") next
      est <- rateslmm:::.lmm_mc_estimate(sim, P[, j - k + 1L] / sim$numeraire[, k])
      if (est$se > 0) out <- c(out, (est$price - sim$P0_pay[j]) / est$se)
    }
  }
  out
}

for (meas in c("terminal", "spot")) for (sch in c("pc", "euler")) {
  test_that(sprintf("V4: deflated bonds are martingales (%s measure, %s)", meas, sch), {
    z <- martingale_z(mart_sim(meas, sch, seed = 100L + nchar(meas) + nchar(sch)))
    expect_gt(length(z), 8)
    expect_lt(max(abs(z)), 3.5)                  # ~15 correlated z-scores, family-wise slack
    expect_lt(abs(mean(z)), 2)                   # no systematic bias
  })
}

test_that("V4: terminal and spot measure agree on swaptions and caplets", {
  a <- mart_sim("terminal", "pc", seed = 7L); b <- mart_sim("spot", "pc", seed = 8L)
  for (ab in list(c(4L, 12L), c(8L, 20L), c(12L, 16L))) {
    S0 <- lmm_swap_rate0(a, ab[1], ab[2])$S0
    pa <- price_swaption_mc(a, ab[1], ab[2], S0); pb <- price_swaption_mc(b, ab[1], ab[2], S0)
    expect_lt(abs(pa$price - pb$price), 3 * sqrt(pa$se^2 + pb$se^2))
  }
  for (i in c(5L, 15L)) {
    pa <- price_caplet_mc(a, i, a$F0[i]); pb <- price_caplet_mc(b, i, b$F0[i])
    expect_lt(abs(pa$price - pb$price), 3 * sqrt(pa$se^2 + pb$se^2))
  }
})

test_that("V4: caplets with time-dependent vol match Black with the integrated variance", {
  x <- mart_inputs()
  sim <- mart_sim("terminal", "pc", seed = 9L)
  for (i in c(4L, 12L, 20L)) {
    sig_i <- function(t) vapply(t, function(s) x$vol(s)[i], numeric(1))
    v_black <- sqrt(stats::integrate(function(t) sig_i(t)^2, 0, x$T_fix[i])$value / x$T_fix[i])
    mc <- price_caplet_mc(sim, i, x$F0[i])
    # midpoint vol per step: allow 3 SE plus a small discretisation term
    expect_lt(abs(mc$price - price_caplet_black(sim, i, x$F0[i], v_black)), 3 * mc$se + 2e-6)
  }
})
