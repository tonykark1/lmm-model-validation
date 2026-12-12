#' Real-data risk backtest of the forward-rate model (ECB euro curve)
#'
#' The LMM is used as a risk model: each day it forecasts the 1-day and
#' 10-day P&L distribution of a small swap book, and the forecasts are scored
#' against what the ECB AAA curve actually did. Forwards are quarterly simple
#' rates out to 10 years; vols and correlations are estimated from history
#' (rolling equal-weight or EWMA), and the simulation uses the terminal-measure
#' drift (over 10 days it is tiny; the forecast is a risk-neutral-drift
#' forecast, which is standard for short-horizon VaR).
#'
#' Three local-vol shapes are compared, all with the same machinery:
#' lognormal (dF = sigma F dW), shifted lognormal (sigma (F + d) dW) and
#' normal (sigma dW). The lognormal model cannot be estimated when forwards
#' are zero or negative, which the euro curve was from 2014 to 2022.
#' @name risk_backtest
NULL

#' Svensson zero rates and discount factors
#'
#' ECB parameterisation: continuously compounded spot rate in percent,
#' z(m) = b0 + b1 f1 + b2 (f1 - e1) + b3 (f2 - e2), f = (1 - e) / x, e = exp(-x),
#' x = m / tau.
#' @param m maturities in years
#' @param p numeric c(beta0, beta1, beta2, beta3, tau1, tau2)
#' @return zero rates (decimals) / discount factors
#' @export
svensson_zero <- function(m, p) {
  m <- pmax(m, 1e-8); x1 <- m / p[5]; x2 <- m / p[6]; e1 <- exp(-x1); e2 <- exp(-x2); f1 <- (1 - e1) / x1
  (p[1] + p[2] * f1 + p[3] * (f1 - e1) + p[4] * ((1 - e2) / x2 - e2)) / 100
}

#' @rdname svensson_zero
#' @export
svensson_discount <- function(m, p) ifelse(m <= 0, 1, exp(-svensson_zero(m, p) * m))

#' ECB euro-area AAA government yield curve, daily Svensson parameters
#'
#' Source: ECB Data Portal, series YC.B.U2.EUR.4F.G_N_A.SV_C_YM.BETA0 to SV_C_YM.TAU2;
#' see inst/extdata/ecb/SOURCE.md.
#' @return data.frame(date, beta0, beta1, beta2, beta3, tau1, tau2)
#' @export
ecb_yield_curves <- function() {
  f <- system.file("extdata", "ecb", "ecb_aaa_svensson_daily.csv", package = "rateslmm")
  if (!nzchar(f)) f <- file.path("inst", "extdata", "ecb", "ecb_aaa_svensson_daily.csv")
  d <- utils::read.csv(f); d$date <- as.Date(d$date); d
}

#' Constant-maturity quarterly forwards from Svensson curves
#' @param params matrix (days x 6) of Svensson parameters
#' @param n_fwd number of forwards
#' @param delta accrual
#' @param offset vector (one per day) of years elapsed since the grid was set:
#'   forward k covers [delta (k-1) - offset, delta k - offset]
#' @return matrix days x n_fwd
#' @export
svensson_forwards <- function(params, n_fwd = 40L, delta = 0.25, offset = 0) {
  params <- as.matrix(params); offset <- rep_len(offset, nrow(params)); TT <- delta * 0:n_fwd
  t(vapply(seq_len(nrow(params)), function(d) {
    P <- svensson_discount(TT - offset[d], params[d, ]); (P[-length(P)] / P[-1] - 1) / delta
  }, numeric(n_fwd)))
}

#' Payer swap values from simulated forwards
#'
#' Spot-starting swaps on a quarterly float / annual fixed grid. Forward 1 is
#' fixed; `Fr` holds forwards 2..N.
#' @param Fr matrix (paths x N-1) of forwards for periods 2..N
#' @param F1 fixed first-period forward
#' @param Pst discount factor to the end of period 1
#' @param nq swap lengths in quarters (multiples of 4)
#' @param K fixed rates, one per swap
#' @param delta accrual
#' @return matrix paths x length(nq)
#' @export
swap_values_from_forwards <- function(Fr, F1, Pst, nq, K, delta = 0.25) {
  Fr <- if (is.matrix(Fr)) Fr else matrix(Fr, 1L)
  n <- nrow(Fr); D <- matrix(0, n, max(nq)); run <- rep(Pst, n); D[, 1] <- run
  for (k in 2:max(nq)) { run <- run / (1 + delta * Fr[, k - 1L]); D[, k] <- run }
  vapply(seq_along(nq), function(i) Pst * (1 + delta * F1) - D[, nq[i]] - K[i] * rowSums(D[, seq(4L, nq[i], 4L), drop = FALSE]), numeric(n))
}

#' Forward-rate model simulation for risk horizons (daily steps)
#'
#' dF_k = mu_k dt + sigma_k g(F_k) dW_k, g = F (ln), F + shift (sln), 1 (n),
#' terminal-measure drift mu_k = -b_k sum over j > k of rho_kj delta b_j / (1 + delta F_j).
#' Log-Euler on F + shift for ln / sln, Euler for n. Time unit = one step.
#' @param F0 initial forwards
#' @param sig per-step vols (log-vol for ln / sln, absolute for n)
#' @param A factor loadings (N x r), rho = A A'
#' @param dist "ln", "sln" or "n"
#' @param shift displacement for "sln"
#' @param n_steps,n_paths steps and paths
#' @param delta accrual
#' @param record steps at which to return the forwards
#' @param nu degrees of freedom of the shocks: Inf for Gaussian, otherwise
#'   multivariate Student-t scaled to unit variance (one chi-square draw per
#'   path and step, shared by all forwards, so the tails are joint)
#'   The lognormal drift keeps the Gaussian -sigma^2/2 term. A Student-t
#'   variable has no moment-generating function, so with t shocks the
#'   lognormal forwards are not exact martingales. This simulator forecasts
#'   real-world VaR and ES over 1 to 10 days and prices nothing, and at daily
#'   vols near 1 percent the drift term is negligible next to the tails.
#' @return list of matrices (paths x N), named by step
#' @export
risk_lmm_simulate <- function(F0, sig, A, dist = c("ln", "sln", "n"), shift = 0.02, n_steps = 10L,
                              n_paths = 10000L, delta = 0.25, record = n_steps, nu = Inf) {
  if (is.finite(nu) && nu <= 2) stop("nu must exceed 2")
  dist <- match.arg(dist); N <- length(F0); A <- as.matrix(A)
  U <- tcrossprod(A); U[lower.tri(U, diag = TRUE)] <- 0; tU <- t(U)
  d <- switch(dist, ln = 0, sln = shift, n = NA)
  F <- matrix(F0, n_paths, N, byrow = TRUE); S <- matrix(sig, n_paths, N, byrow = TRUE); tA <- t(A)
  out <- list()
  for (s in seq_len(n_steps)) {
    b <- if (dist == "n") S else S * (F + d)
    mu <- -b * ((delta * b / (1 + delta * F)) %*% tU)
    dW <- matrix(stats::rnorm(n_paths * ncol(A)), n_paths) %*% tA
    if (is.finite(nu)) dW <- dW * sqrt((nu - 2) / stats::rchisq(n_paths, nu))
    F <- if (dist == "n") F + mu + S * dW else { X <- F + d; X * exp(mu / X - 0.5 * S^2 + S * dW) - d }
    if (s %in% record) out[[as.character(s)]] <- F
  }
  out
}

#' Factor loadings for a correlation structure estimated from data
#' @param C empirical correlation matrix
#' @param type "full" (C itself), "exp" (fitted exp(-beta |T_i - T_j|)) or
#'   "pca2" (two principal components, rescaled to unit diagonal)
#' @param TT forward times
#' @return A (N x r) with attribute "beta" for "exp"
#' @export
risk_corr_factor <- function(C, type = c("full", "exp", "pca2"), TT) {
  type <- match.arg(type)
  root <- function(R, r = NULL) lmm_factor_loadings(R, r)$B   # eigen loadings, unit diagonal
  if (type == "full") return(root(C))
  if (type == "pca2") return(root(C, 2L))
  dT <- abs(outer(TT, TT, "-")); od <- upper.tri(C)
  b <- stats::optimize(function(b) sum((C[od] - exp(-b * dT[od]))^2), c(1e-4, 10), tol = 1e-8)$minimum
  A <- root(exp(-b * dT)); attr(A, "beta") <- b; A
}

#' Kupiec, Christoffersen, Basel, Acerbi-Szekely and Berkowitz backtests
#' @param exc logical exception indicator
#' @param p exception probability (e.g. 0.01)
#' @return named list / number
#' @export
backtest_kupiec <- function(exc, p) {
  n <- length(exc); x <- sum(exc); ph <- x / n
  ll <- function(q) (n - x) * log1p(-q) + if (x > 0) x * log(q) else 0
  lr <- -2 * (ll(p) - (if (x == 0 || x == n) 0 else ll(ph)))
  c(n = n, x = x, rate = ph, lr = lr, p_value = stats::pchisq(lr, 1, lower.tail = FALSE))
}

#' @rdname backtest_kupiec
#' @export
backtest_christoffersen <- function(exc) {
  a <- exc[-length(exc)]; b <- exc[-1]
  n00 <- sum(!a & !b); n01 <- sum(!a & b); n10 <- sum(a & !b); n11 <- sum(a & b)
  xl <- function(k, q) if (k == 0) 0 else k * log(q)
  p01 <- n01 / max(n00 + n01, 1); p11 <- n11 / max(n10 + n11, 1); p1 <- (n01 + n11) / (n00 + n01 + n10 + n11)
  l0 <- xl(n00 + n10, 1 - p1) + xl(n01 + n11, p1)
  l1 <- xl(n00, 1 - p01) + xl(n01, p01) + xl(n10, 1 - p11) + xl(n11, p11)
  lr <- -2 * (l0 - l1)
  c(lr = lr, p_value = stats::pchisq(lr, 1, lower.tail = FALSE), p01 = p01, p11 = p11)
}

#' @rdname backtest_kupiec
#' @param x exceptions
#' @param n observations
#' @export
basel_zone <- function(x, n = 250L, p = 0.01) {
  cp <- stats::pbinom(x, n, p)                       # Basel: zone by P(X <= x)
  ifelse(cp >= 0.9999, "red", ifelse(cp >= 0.95, "yellow", "green"))
}

#' @rdname backtest_kupiec
#' @param loss realized losses
#' @param var VaR at level 1 - alpha
#' @param es ES at that level
#' @param alpha tail probability
#' @export
backtest_es_z2 <- function(loss, var, es, alpha = 0.025) 1 - sum(loss * (loss > var) / es) / (length(loss) * alpha)

#' @rdname backtest_kupiec
#' @param u PIT values in (0, 1)
#' @export
backtest_berkowitz <- function(u) {
  z <- stats::qnorm(pmin(pmax(u, 1e-6), 1 - 1e-6)); y <- z[-1]; x <- z[-length(z)]
  f <- stats::lm(y ~ x); s <- sqrt(mean(stats::residuals(f)^2))
  l1 <- sum(stats::dnorm(y, stats::fitted(f), s, log = TRUE)); l0 <- sum(stats::dnorm(y, log = TRUE))
  lr <- -2 * (l0 - l1)
  c(mean = mean(z), sd = stats::sd(z), ar1 = unname(stats::coef(f)[2]), lr = lr, p_value = stats::pchisq(lr, 3, lower.tail = FALSE))
}

#' Fit Student-t degrees of freedom by maximum likelihood
#'
#' The data are standardised to unit variance and fitted with a unit-variance
#' t density, so only the tail weight is estimated.
#' @param z numeric sample
#' @param bounds search range for nu
#' @return nu
#' @export
fit_t_nu <- function(z, bounds = c(2.2, 200)) {
  z <- (z - mean(z)) / stats::sd(z)
  nll <- function(lnu) { nu <- 2 + exp(lnu); c <- sqrt(nu / (nu - 2))
    -sum(stats::dt(z * c, nu, log = TRUE) + log(c)) }
  2 + exp(stats::optimize(nll, log(bounds - 2), tol = 1e-6)$minimum)
}

#' FZ0 joint loss of (VaR, ES) and a Diebold-Mariano comparison
#'
#' FZ0 (Patton, Ziegel and Chen 2019), written for the P&L y = -loss with
#' v = -VaR and e = -ES (both negative):
#' S = -I(y <= v) (v - y) / (alpha e) + v / e + log(-e) - 1.
#' Lower is better. It is the consistent score for the pair, so averages of it
#' rank models by how good their whole tail forecast is.
#' @param loss realized losses
#' @param var,es VaR and ES forecasts (positive, at tail probability alpha)
#' @param alpha tail probability
#' @return per-day scores
#' @export
fz0_loss <- function(loss, var, es, alpha = 0.025) {
  y <- -loss; v <- -var; e <- -es
  -((y <= v) * (v - y)) / (alpha * e) + v / e + log(-e) - 1
}

#' @rdname fz0_loss
#' @param d score differences (model A minus model B)
#' @param lag Newey-West lag
#' @return c(mean, t, p_value): negative mean means A scores better
#' @export
dm_test <- function(d, lag = 5L) {
  d <- d[is.finite(d)]; n <- length(d); m <- mean(d); u <- d - m
  v <- sum(u^2) / n
  for (k in seq_len(lag)) v <- v + 2 * (1 - k / (lag + 1)) * sum(u[-(1:k)] * u[1:(n - k)]) / n
  tt <- m / sqrt(v / n); c(mean = m, t = tt, p_value = 2 * stats::pnorm(-abs(tt)))
}

#' Default variant grid for the backtest
#' @return data.frame(vol, dist, corr)
#' @export
risk_variants <- function() expand.grid(corr = c("full", "exp", "pca2"), dist = c("ln", "sln", "n"),
                                        vol = c("hist250", "hist750", "ewma97"), stringsAsFactors = FALSE)[, 3:1]

#' One forecast day of the risk backtest
#'
#' @param t row index of the forecast date
#' @param ctx list(dates, params, cm) from risk_backtest_context()
#' @param n_paths paths per variant
#' @param variants output of risk_variants(); an optional column `shock`
#'   ("gauss", "t5" or "t_est", nu fitted each day to the first principal
#'   component of the window) picks the shock distribution
#' @param shift displacement for "sln"
#' @param horizons horizons in observation days
#' @param seed base seed (common random numbers across variants)
#' @return list(pnl = data.frame, diag = data.frame)
#' @export
risk_backtest_day <- function(t, ctx, n_paths = 20000L, variants = risk_variants(), shift = 0.02,
                              horizons = c(1L, 10L), seed = 1L) {
  delta <- 0.25; nq <- c(8L, 20L, 40L); N <- 40L; TT <- delta * 1:N; pt <- ctx$params[t, ]
  P <- svensson_discount(TT, pt); A <- vapply(nq, function(q) sum(P[seq(4L, q, 4L)]), 1); K <- (1 - P[nq]) / A
  W <- cbind(pay2 = c(1, 0, 0), pay5 = c(0, 1, 0), pay10 = c(0, 0, 1),
             steep2s10s = c(-A[3] / A[1], 0, 1), fly2s5s10s = c(0.5 * A[2] / A[1], -1, 0.5 * A[2] / A[3]))
  F0 <- ctx$cm[t, ]; Ff <- F0[-1]
  real <- lapply(horizons, function(h) {
    s <- as.numeric(ctx$dates[t + h] - ctx$dates[t]) / 365
    Pst <- P[1] / svensson_discount(s, pt)
    Fr <- svensson_forwards(matrix(ctx$params[t + h, ], 1), N, delta, s)[1, -1]
    base <- swap_values_from_forwards(Ff, F0[1], Pst, nq, K)
    list(Pst = Pst, base = base, pnl = 1e4 * (swap_values_from_forwards(Fr, F0[1], Pst, nq, K) - base) %*% W)
  })
  out <- list(); dg <- list(); if (is.null(variants$shock)) variants$shock <- "gauss"
  for (v in seq_len(nrow(variants))) {
    vol <- variants$vol[v]; dist <- variants$dist[v]; cr <- variants$corr[v]; sh <- variants$shock[v]
    Wn <- switch(vol, hist250 = 250L, hist750 = 750L, ewma97 = 750L)
    X <- ctx$cm[(t - Wn):t, -1, drop = FALSE]
    ok <- dist != "ln" || all(X > 0)
    if (ok) {
      X <- switch(dist, ln = log(X), sln = log(X + shift), n = X)
      G <- diff(X); w <- if (vol == "ewma97") 0.97^((nrow(G) - 1):0) else rep(1, nrow(G)); w <- w / sum(w)
      Cv <- crossprod(G * sqrt(w)); sig <- sqrt(diag(Cv)); C <- Cv / tcrossprod(sig)
      Af <- risk_corr_factor(C, cr, TT[-1])
      ee <- eigen(C, symmetric = TRUE); ev <- ee$values
      nu <- switch(sh, gauss = Inf, t5 = 5, t_est = fit_t_nu(sweep(G, 2, sig, "/") %*% ee$vectors[, 1]))
      set.seed(seed + t)
      sim <- risk_lmm_simulate(Ff, sig, Af, dist, shift, max(horizons), n_paths, delta, record = horizons, nu = nu)
      dg[[v]] <- data.frame(date = ctx$dates[t], vol, dist, corr = cr, shock = sh, nu = nu, beta = if (cr == "exp") attr(Af, "beta") else NA,
                            pc2_share = sum(ev[1:2]) / sum(ev), sig_2y = sig[7], sig_10y = sig[39])
    }
    for (hi in seq_along(horizons)) {
      r <- real[[hi]]
      if (ok) {
        sp <- 1e4 * sweep(swap_values_from_forwards(sim[[as.character(horizons[hi])]], F0[1], r$Pst, nq, K), 2, r$base) %*% W
        nsub <- n_paths %/% 10L
        st <- vapply(seq_len(ncol(W)), function(b) {
          L <- -sp[, b]; q <- stats::quantile(L, c(0.975, 0.99), names = FALSE, type = 7)
          c(q[2], q[1], mean(L[L >= q[1]]), stats::quantile(L[1:nsub], 0.99, names = FALSE),
            mean(sp[, b] <= r$pnl[b]), stats::sd(L))
        }, numeric(6))
      } else st <- matrix(NA_real_, 6, ncol(W))
      out[[length(out) + 1L]] <- data.frame(date = ctx$dates[t], vol, dist, corr = cr, shock = sh, horizon = horizons[hi],
                                            book = colnames(W), realized = as.numeric(r$pnl), var99 = st[1, ],
                                            var975 = st[2, ], es975 = st[3, ], var99_sub = st[4, ], pit = st[5, ], sd = st[6, ])
    }
  }
  list(pnl = do.call(rbind, out), diag = do.call(rbind, dg))
}

#' Inputs for risk_backtest_day(): dates, Svensson parameters, CM forwards
#' @param curves output of ecb_yield_curves()
#' @export
risk_backtest_context <- function(curves = ecb_yield_curves()) {
  pm <- as.matrix(curves[, c("beta0", "beta1", "beta2", "beta3", "tau1", "tau2")])
  list(dates = curves$date, params = pm, cm = svensson_forwards(pm, 40L, 0.25))
}

#' Score the backtest output
#'
#' 1-day forecasts use every day; 10-day forecasts use non-overlapping
#' windows (every 10th day) so the tests' independence assumption holds.
#' @param pnl the `pnl` table of the stacked daily results
#' @param from,to optional date range
#' @return data.frame, one row per variant x horizon x book, or NULL if no group is scorable
#' @export
risk_backtest_summary <- function(pnl, from = NULL, to = NULL) {
  if (!is.null(from)) pnl <- pnl[pnl$date >= as.Date(from), ]
  if (!is.null(to)) pnl <- pnl[pnl$date <= as.Date(to), ]
  if (!nrow(pnl)) return(NULL)
  if (is.null(pnl$shock)) pnl$shock <- "gauss"
  key <- interaction(pnl$vol, pnl$dist, pnl$corr, pnl$shock, pnl$horizon, pnl$book, drop = TRUE, sep = "|")
  rows <- lapply(split(pnl, key), function(d) {
    d <- d[order(d$date), ]
    horizon <- d$horizon[1]
    n_all <- nrow(d)
    d <- d[!is.na(d$var99), ]
    coverage <- nrow(d) / n_all
    if (nrow(d) == 0L) return(NULL)
    if (horizon > 1L) d <- d[seq(1L, nrow(d), by = horizon), ]
    if (nrow(d) < 50L) return(NULL)
    L <- -d$realized; e99 <- L > d$var99; kp <- backtest_kupiec(e99, 0.01); ch <- backtest_christoffersen(e99)
    bk <- if (all(is.na(d$pit))) c(sd = NA, ar1 = NA, p_value = NA) else backtest_berkowitz(d$pit)
    zones <- if (d$horizon[1] == 1 && nrow(d) >= 250) table(factor(basel_zone(stats::filter(e99, rep(1, 250), sides = 1)[-(1:249)]), c("green", "yellow", "red"))) else c(NA, NA, NA)
    data.frame(vol = d$vol[1], dist = d$dist[1], corr = d$corr[1], shock = d$shock[1], horizon = d$horizon[1], book = d$book[1],
               n = nrow(d), coverage = coverage, exc99 = kp[["x"]], rate99 = kp[["rate"]], kupiec_p = kp[["p_value"]],
               christ_p = ch[["p_value"]], exc99_sub = sum(L > d$var99_sub), exc975 = sum(L > d$var975),
               es_z2 = backtest_es_z2(L, d$var975, d$es975), berk_p = bk[["p_value"]], pit_sd = bk[["sd"]],
               pit_ar1 = bk[["ar1"]], red_share = zones[3] / sum(zones), yellow_share = zones[2] / sum(zones),
               mean_var99 = mean(d$var99), fz0 = mean(fz0_loss(L, d$var975, d$es975)))
  })
  out <- do.call(rbind, rows)
  if (!is.null(out)) rownames(out) <- NULL
  out
}

#' Recalibrate VaR and ES forecasts with past realized P&L
#'
#' Each variant x horizon x book is treated separately. The forecast for row
#' t is rescaled using only rows whose P&L was known by then (at least
#' `horizon` rows earlier), over the last `window` scorable rows.
#'
#' * "scale": one factor k, the root mean square of realized / model sd,
#'   multiplies VaR, ES and sd. The model's shape is kept; only its width changes.
#' * "conformal": VaR99 is multiplied by the split-conformal quantile of past
#'   loss / VaR99 at 99% (the ceiling((n + 1) 0.99)-th order statistic, so
#'   coverage is at least 99% if the scores are exchangeable). VaR97.5 and
#'   ES97.5 are multiplied by the same quantity at 97.5%.
#'
#' The simulated distribution is not stored, so PITs cannot be recomputed and
#' are set to NA.
#' @param pnl the `pnl` table of the stacked daily results
#' @param method "scale" or "conformal"
#' @param window past scorable rows used per forecast
#' @return `pnl` with var99, var975, es975, var99_sub and sd rescaled, pit NA,
#'   and `factor` (the VaR99 multiplier). Rows without a full window are NA.
#' @export
risk_recalibrate <- function(pnl, method = c("scale", "conformal"), window = 500L) {
  method <- match.arg(method)
  if (is.null(pnl$shock)) pnl$shock <- "gauss"
  cq <- function(s, a) { n <- length(s); k <- min(n, ceiling((n + 1) * a)); sort(s, partial = k)[k] }
  key <- interaction(pnl$vol, pnl$dist, pnl$corr, pnl$shock, pnl$horizon, pnl$book, drop = TRUE)
  f99 <- f975 <- rep(NA_real_, nrow(pnl))
  for (idx in split(seq_len(nrow(pnl)), key)) {
    idx <- idx[order(pnl$date[idx])]; h <- pnl$horizon[idx[1]]
    ok <- !is.na(pnl$var99[idx]); valid <- which(ok); m <- cumsum(ok)
    L <- -pnl$realized[idx]; z <- pnl$realized[idx] / pnl$sd[idx]
    s99 <- L / pnl$var99[idx]; s975 <- L / pnl$var975[idx]
    for (t in which(ok)) {
      if (t <= h || m[t - h] < window) next
      past <- valid[(m[t - h] - window + 1L):m[t - h]]
      if (method == "scale") f99[idx[t]] <- f975[idx[t]] <- sqrt(mean(z[past]^2))
      else { f99[idx[t]] <- cq(s99[past], 0.99); f975[idx[t]] <- cq(s975[past], 0.975) }
    }
  }
  pnl$var99 <- pnl$var99 * f99; pnl$var99_sub <- pnl$var99_sub * f99
  pnl$var975 <- pnl$var975 * f975; pnl$es975 <- pnl$es975 * f975
  pnl$sd <- if (method == "scale") pnl$sd * f99 else ifelse(is.na(f99), NA, pnl$sd)
  pnl$pit <- NA_real_; pnl$factor <- f99
  pnl
}
