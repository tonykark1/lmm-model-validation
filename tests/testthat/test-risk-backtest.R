context("Real-data risk backtest machinery (ECB curve)")

test_that("Svensson curve: short end, discounting, ECB data loads", {
  p <- c(2, -1, 0.5, 0.3, 2, 8)
  expect_equal(svensson_zero(1e-9, p), (p[1] + p[2]) / 100, tolerance = 1e-8)
  expect_equal(svensson_discount(5, p), exp(-5 * svensson_zero(5, p)))
  cv <- ecb_yield_curves()
  expect_gt(nrow(cv), 5000); expect_false(anyNA(cv))
  expect_equal(as.character(cv$date[1]), "2004-09-06")
  F <- svensson_forwards(as.matrix(cv[c(1, 3000), -1]))
  expect_equal(dim(F), c(2L, 40L))
  P10 <- svensson_discount(10, as.numeric(cv[1, -1]))
  expect_equal(prod(1 / (1 + 0.25 * F[1, ])), P10, tolerance = 1e-12)   # forwards rebuild the curve
})

test_that("par swaps value to zero; P&L sign is right", {
  p <- c(3, -1, 0.5, 0.3, 2, 8); TT <- 0.25 * 1:40; P <- svensson_discount(TT, p)
  F <- svensson_forwards(matrix(p, 1))[1, ]; nq <- c(8L, 20L, 40L)
  K <- vapply(nq, function(q) (1 - P[q]) / sum(P[seq(4L, q, 4L)]), 1)
  v <- swap_values_from_forwards(F[-1], F[1], P[1], nq, K)
  expect_equal(as.numeric(v), c(0, 0, 0), tolerance = 1e-14)
  up <- swap_values_from_forwards(F[-1] + 1e-4, F[1], P[1], nq, K)
  expect_true(all(up > 0)); expect_lt(up[1], up[3])                   # payer gains when rates rise, more for 10y
})

test_that("simulator: terminal-measure martingale for all three shapes", {
  N <- 8L; F0 <- seq(0.03, 0.05, length.out = N); TT <- 1:N
  A <- risk_corr_factor(exp(-0.1 * abs(outer(TT, TT, "-"))), "full", TT)
  for (dist in c("ln", "sln", "n")) {
    sig <- if (dist == "n") rep(0.01 * 0.04, N) else rep(0.02, N)       # per step, ~ 30% a year over 250 steps
    set.seed(3)
    Fs <- risk_lmm_simulate(F0, sig, A, dist, 0.02, 250L, 40000L, delta = 1)[[1]]
    for (k in c(1L, 4L)) {
      Y <- apply(1 + Fs[, (k + 1):N, drop = FALSE], 1, prod)              # P(t,T_k) / P(t,T_N)
      expect_lt(abs(mean(Y) - prod(1 + F0[(k + 1):N])), 3.5 * sd(Y) / 200, label = paste(dist, k))
    }
  }
  set.seed(4)   # normal model: last forward is driftless Gaussian
  Fn <- risk_lmm_simulate(F0, rep(4e-4, N), A, "n", n_steps = 100L, n_paths = 40000L, delta = 1)[[1]][, N]
  expect_equal(sd(Fn), 4e-4 * 10, tolerance = 0.02)
  expect_lt(abs(mean(Fn) - F0[N]), 3.5 * sd(Fn) / 200)
})

test_that("correlation structures: exponential fit recovers beta; PCA has unit diagonal", {
  TT <- 0.25 * 1:39; C <- exp(-0.3 * abs(outer(TT, TT, "-")))
  A <- risk_corr_factor(C, "exp", TT)
  expect_equal(attr(A, "beta"), 0.3, tolerance = 1e-5)
  expect_equal(tcrossprod(A), C, tolerance = 1e-6)
  A2 <- risk_corr_factor(C, "pca2", TT)
  expect_equal(dim(A2), c(39L, 2L)); expect_equal(rowSums(A2^2), rep(1, 39))
})

test_that("backtest statistics on known cases", {
  expect_equal(basel_zone(c(4, 5, 9, 10)), c("green", "yellow", "yellow", "red"))   # Basel 250-day table
  k <- backtest_kupiec(c(rep(TRUE, 3), rep(FALSE, 247)), 0.01)
  expect_equal(k[["x"]], 3); expect_gt(k[["p_value"]], 0.5)
  expect_lt(backtest_kupiec(c(rep(TRUE, 15), rep(FALSE, 235)), 0.01)[["p_value"]], 1e-4)
  clus <- c(rep(FALSE, 100), rep(TRUE, 5), rep(FALSE, 395))
  expect_lt(backtest_christoffersen(clus)[["p_value"]], 1e-3)
  set.seed(5); nz <- 200000; L <- rnorm(nz); v <- qnorm(0.975); es <- dnorm(v) / 0.025
  expect_lt(abs(backtest_es_z2(L, rep(v, nz), rep(es, nz))), 0.05)          # right ES: Z2 ~ 0
  expect_lt(backtest_es_z2(1.5 * L, rep(v, nz), rep(es, nz)), -0.3)          # fat losses: Z2 < 0
  expect_gt(backtest_berkowitz(runif(2000))[["p_value"]], 0.001)
  expect_lt(backtest_berkowitz(pnorm(rnorm(2000, 0, 1.4)))[["p_value"]], 1e-6)
})

test_that("one real backtest day runs and is internally consistent", {
  ctx <- risk_backtest_context(); t <- which(ctx$dates == as.Date("2008-10-01"))
  v <- risk_variants()[c(1, 4, 7, 9), ]
  r <- risk_backtest_day(t, ctx, n_paths = 4000L, variants = v)
  p <- r$pnl
  expect_equal(nrow(p), nrow(v) * 2 * 5)
  expect_true(all(p$var99 > p$var975, na.rm = TRUE)); expect_true(all(p$es975 > p$var975, na.rm = TRUE))
  expect_true(all(p$pit >= 0 & p$pit <= 1, na.rm = TRUE))
  ten <- p[p$horizon == 10 & p$book == "pay10", ]; one <- p[p$horizon == 1 & p$book == "pay10", ]
  expect_true(all(ten$sd / one$sd > 2.4 & ten$sd / one$sd < 4))          # ~ sqrt(10)
  # lognormal is unusable once forwards go negative
  t2 <- which(ctx$dates == as.Date("2016-06-01"))
  r2 <- risk_backtest_day(t2, ctx, n_paths = 2000L, variants = risk_variants()[c(1, 4, 7), ])
  expect_true(all(is.na(r2$pnl$var99[r2$pnl$dist == "ln"])))
  expect_false(anyNA(r2$pnl$var99[r2$pnl$dist != "ln"]))
})

test_that("Student-t shocks: unit variance, fat tails; nu fit and FZ0 / DM behave", {
  A <- matrix(1, 1, 1)
  set.seed(6); x <- risk_lmm_simulate(0, 1, A, "n", n_steps = 1L, n_paths = 400000L, nu = 5)[[1]][, 1]
  expect_equal(sd(x), 1, tolerance = 0.02)
  expect_gt(mean(abs(x) > 3), 3 * 2 * pnorm(-3))                      # t5 tail >> Gaussian tail
  set.seed(7); expect_equal(fit_t_nu(rt(20000, 5)), 5, tolerance = 0.15)
  expect_gt(fit_t_nu(rnorm(20000)), 30)
  # FZ0: the true (VaR, ES) scores better than a too-small pair, on average
  set.seed(8); L <- rt(50000, 4) / sqrt(2); a <- 0.025
  q <- quantile(rt(2e6, 4) / sqrt(2), c(1 - a)); sm <- rt(2e6, 4) / sqrt(2); es <- mean(sm[sm >= q])
  good <- fz0_loss(L, q, es, a); bad <- fz0_loss(L, qnorm(1 - a), dnorm(qnorm(1 - a)) / a, a)
  dm <- dm_test(good - bad)
  expect_lt(dm[["mean"]], 0); expect_lt(dm[["p_value"]], 0.01)
  # backtest day carries the shock label and a fitted nu
  ctx <- risk_backtest_context(); t <- which(ctx$dates == as.Date("2008-10-01"))
  v <- data.frame(vol = "ewma97", dist = "n", corr = "full", shock = c("gauss", "t_est"), stringsAsFactors = FALSE)
  r <- risk_backtest_day(t, ctx, n_paths = 4000L, variants = v)
  expect_equal(sort(unique(r$pnl$shock)), c("gauss", "t_est"))
  expect_true(is.finite(r$diag$nu[2]) && r$diag$nu[2] > 2)
  g <- r$pnl[r$pnl$shock == "gauss" & r$pnl$horizon == 1, ]; tt <- r$pnl[r$pnl$shock == "t_est" & r$pnl$horizon == 1, ]
  expect_true(all(tt$es975 / tt$var975 > g$es975 / g$var975 - 0.01))  # fatter tail: higher ES/VaR ratio
})

test_that("risk summary handles missing forecasts and measures coverage before thinning", {
  n <- 600L
  daily <- data.frame(
    date = as.Date("2020-01-01") + seq_len(n), vol = "hist250", dist = "n", corr = "full",
    horizon = 10L, book = "pay10", realized = sin(seq_len(n)), var99 = 2,
    var99_sub = 2, var975 = 1.5, es975 = 2, pit = pnorm(sin(seq_len(n)))
  )
  daily$var99[1:50] <- NA_real_
  unavailable <- daily
  unavailable$dist <- "ln"
  unavailable$var99 <- NA_real_
  score <- risk_backtest_summary(rbind(daily, unavailable))
  expect_equal(score$dist, "n")
  expect_equal(score$n, 55)
  expect_equal(score$coverage, 550 / 600)
  expect_null(risk_backtest_summary(unavailable))
})

test_that("recalibration uses only past P&L and repairs a mis-scaled model", {
  n <- 4000L; set.seed(9); y <- 2 * rnorm(n)                     # true sd 2, model says 1
  es <- dnorm(qnorm(0.975)) / 0.025
  d <- data.frame(date = as.Date("2000-01-01") + seq_len(n), vol = "hist250", dist = "n", corr = "full",
                  horizon = 1L, book = "pay10", realized = y, var99 = qnorm(0.99), var975 = qnorm(0.975),
                  es975 = es, var99_sub = qnorm(0.99), pit = pnorm(y), sd = 1)
  for (m in c("scale", "conformal")) {
    r <- risk_recalibrate(d, m, window = 500L)
    expect_true(all(is.na(r$var99[1:500])) && all(!is.na(r$var99[501:n])))
    e <- (-r$realized > r$var99)[501:n]
    expect_gt(backtest_kupiec(e, 0.01)[["p_value"]], 0.01)       # raw model breaches about 12%
    d2 <- d; d2$realized[2000] <- 100; r2 <- risk_recalibrate(d2, m, window = 500L)
    expect_identical(r2$var99[1:2000], r$var99[1:2000])            # no look-ahead
    if (m == "scale") expect_false(identical(r2$var99[2001], r$var99[2001]))
  }
  expect_equal(median(risk_recalibrate(d, "scale")$factor, na.rm = TRUE), 2, tolerance = 0.05)
  h10 <- risk_recalibrate(transform(d, horizon = 10L), "scale", window = 500L)
  expect_true(all(is.na(h10$var99[1:509])) && !is.na(h10$var99[510]))   # waits for 10-day P&L to be known
})
