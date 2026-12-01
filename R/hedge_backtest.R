#' Delta-hedge backtest of a European swaption along LMM paths
#'
#' A dealer sells a payer swaption (expiry T_a, swap over forwards a..b),
#' charges the Black premium at a hedge vol sigma_h and delta-hedges with the
#' forward-starting payer swap at strike K, rebalancing f times a year. The
#' residual cash is held in the swap's annuity, so in annuity units the
#' hedge is
#'   X = Black(S0, K, sigma_h, T_a) + sum_k N(d1_k) (S_(k+1) - S_k) - (S(T_a) - K)^+,
#' with d1_k from sigma_h and the time left to expiry. X times the annuity at
#' expiry is the money left over at T_a; A0 * X is reported in bp of notional.
#'
#' Statistics are taken under the annuity measure: each path is weighted by
#' w = (A(T_a) / numeraire(T_a)) * N0 / A0, which has mean one. Under that
#' measure the swap rate is a martingale, so the mean P&L equals the premium
#' charged minus the Monte Carlo value of the swaption whatever the delta.
#' What hedging changes is the spread of the P&L:
#'   * at the right vol the spread should fall like 1 / sqrt(rebalances), down
#'     to a floor set by how far the LMM swap rate is from lognormal;
#'   * at a wrong vol it stops falling, and the P&L converges path by path to
#'     1/2 int Gamma S^2 (sigma_h^2 - sigma^2) dt, so its sign is set by the
#'     sign of the vol error (sold too cheap: lose on almost every path).
#'
#' The simulation stops at expiry (`horizon`), so only forwards up to b and
#' times up to T_a are simulated.
#' @name hedge
NULL

#' Swaption delta-hedge backtest (one simulation)
#'
#' @param tenor list(F0, deltas, T_fix, T_pay)
#' @param a,b first and last forward of the underlying swap (expiry T_fix[a])
#' @param m float periods per fixed coupon (see lmm_fixed_leg)
#' @param vol,rho LMM vols and correlation, as in lmm_simulate()
#' @param hedge_vols Black vols used to price and hedge (default: the
#'   Hull-White 2000 vol of the swaption)
#' @param freqs rebalancing frequencies per year; every rebalancing date must be
#'   on the simulation grid (period length / steps_per_period)
#' @param K strike (default ATM forward swap rate)
#' @param n_paths,steps_per_period,scheme,antithetic,P0_fix1,seed as in lmm_simulate()
#' @return list(X = array paths x freq x vol of annuity-unit P&L, w = path
#'   weights, payoff, S0, A0, K, T_a, freqs, hedge_vols, antithetic)
#' @export
hedge_swaption_backtest <- function(tenor, a, b, m = 1L, vol, rho, hedge_vols = NULL,
                                    freqs = c(1, 2, 4, 8, 16, 32, 64), K = NULL,
                                    n_paths = 20000L, steps_per_period = 16L, scheme = "pc",
                                    antithetic = TRUE, P0_fix1 = 1, seed = NULL) {
  keep <- seq_len(b)
  tn <- list(F0 = tenor$F0[keep], deltas = tenor$deltas[keep], T_fix = tenor$T_fix[keep],
             T_pay = tenor$T_pay[keep])
  vol_b <- if (is.function(vol)) function(t) vol(t)[keep] else vol[keep]
  rho_b <- rho[keep, keep]
  leg <- lmm_fixed_leg(a, b, tn$deltas, m)
  hw <- swaption_vol_hw2000(tn, a, b, vol_b, rho_b, leg$idx, leg$tau, P0_fix1)
  S0 <- hw$S0; A0 <- hw$A0; Ta <- tn$T_fix[a]
  if (is.null(K)) K <- S0
  if (is.null(hedge_vols)) hedge_vols <- hw$vol
  N0 <- P0_fix1 / prod(1 + tn$deltas * tn$F0)
  on_grid <- function(t, f) abs(t * f - round(t * f)) < 1e-7
  if (!all(on_grid(Ta, freqs))) stop("expiry must be a whole number of rebalancing periods")
  dt_grid <- min(diff(c(0, tn$T_fix))) / steps_per_period
  if (!all(on_grid(1 / freqs, 1 / dt_grid))) stop("rebalancing dates must lie on the simulation grid")

  idx <- a:b; rel <- leg$idx - a + 1L; d <- tn$deltas[idx]
  state <- function(L) {
    P <- 1 / t(apply(1 + sweep(L[, idx, drop = FALSE], 2, d, `*`), 1, cumprod))  # P(t, T_pay_j) / P(t, T_a)
    if (length(idx) == 1L) P <- matrix(P, ncol = 1)
    A <- as.numeric(P[, rel, drop = FALSE] %*% leg$tau)
    list(S = (1 - P[, ncol(P)]) / A, A = A, Pn = P[, ncol(P)])
  }
  bdelta <- function(S, s, tau) stats::pnorm((log(S / K) + 0.5 * s^2 * tau) / (s * sqrt(tau)))

  nf <- length(freqs); nh <- length(hedge_vols)
  gains <- dlt <- array(0, c(1L, nf, nh)); S_last <- NULL
  out <- new.env()
  obs <- function(t, L) {
    if (t > Ta + 1e-10) return(invisible())
    hit <- which(on_grid(t, freqs))
    if (!length(hit)) return(invisible())
    st <- state(L); np <- length(st$S)
    if (t == 0) {
      gains <<- array(0, c(np, nf, nh)); dlt <<- array(0, c(np, nf, nh))
      S_last <<- matrix(st$S, np, nf)
    } else {
      for (f in hit) {
        dS <- st$S - S_last[, f]
        gains[, f, ] <<- gains[, f, , drop = FALSE] + dlt[, f, , drop = FALSE] * dS
        S_last[, f] <<- st$S
      }
    }
    if (t < Ta - 1e-10) {
      for (h in seq_len(nh)) {
        dv <- bdelta(st$S, hedge_vols[h], Ta - t)
        for (f in hit) dlt[, f, h] <<- dv
      }
    } else {
      out$payoff <- pmax(st$S - K, 0)
      out$w <- st$A / st$Pn * N0 / A0
    }
    invisible()
  }
  lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vol_b, rho = rho_b, n_paths = n_paths,
               steps_per_period = steps_per_period, scheme = scheme, antithetic = antithetic,
               P0_fix1 = P0_fix1, keep_snapshots = FALSE, seed = seed, observer = obs, horizon = Ta)
  prem <- vapply(hedge_vols, function(s) black_price(S0, K, s, Ta), numeric(1))
  X <- gains
  for (h in seq_len(nh)) X[, , h] <- prem[h] + gains[, , h] - out$payoff
  list(X = X, w = out$w, payoff = out$payoff, S0 = S0, A0 = A0, K = K, T_a = Ta, freqs = freqs,
       hedge_vols = hedge_vols, vol_hw2000 = hw$vol, antithetic = antithetic)
}

#' Summarise one or more hedge backtests (pooled over batches)
#'
#' @param runs a hedge_swaption_backtest() result or a list of them (same setup)
#' @return list(table = data.frame(hedge_vol, freq, n_rebal, mean_bp, se_bp,
#'   sd_bp, p_gain, pred_bp, vega_pred_bp), price_bp, price_se_bp, vol_mc,
#'   w_mean, slope (log sd vs log rebalances at each hedge vol, fitted over
#'   freqs <= slope_max_freq))
#' @param slope_max_freq highest frequency used in the slope fit
#' @export
hedge_summary <- function(runs, slope_max_freq = 16) {
  if (!is.null(runs$X)) runs <- list(runs)
  r1 <- runs[[1]]; A0 <- r1$A0; S0 <- r1$S0; K <- r1$K; Ta <- r1$T_a
  # per-path (or per antithetic pair) samples, pooled
  pairs <- function(r, v) if (isTRUE(r$antithetic)) { n <- length(v) / 2; 0.5 * (v[seq_len(n)] + v[n + seq_len(n)]) } else v
  pool <- function(fun) unlist(lapply(runs, fun))
  w <- pool(function(r) r$w)
  pay_w <- pool(function(r) pairs(r, r$w * r$payoff))
  price <- A0 * mean(pay_w); price_se <- A0 * stats::sd(pay_w) / sqrt(length(pay_w))
  vol_mc <- implied_vol_black(price, A0, S0, K, Ta)
  vega <- A0 * S0 * sqrt(Ta) * stats::dnorm((log(S0 / K) + 0.5 * vol_mc^2 * Ta) / (vol_mc * sqrt(Ta)))
  rows <- list()
  for (h in seq_along(r1$hedge_vols)) for (f in seq_along(r1$freqs)) {
    x <- pool(function(r) r$X[, f, h])
    wx <- pool(function(r) pairs(r, r$w * r$X[, f, h]))
    mu <- mean(w * x)
    rows[[length(rows) + 1L]] <- data.frame(
      hedge_vol = r1$hedge_vols[h], freq = r1$freqs[f], n_rebal = r1$freqs[f] * Ta,
      mean_bp = 1e4 * A0 * mu, se_bp = 1e4 * A0 * stats::sd(wx) / sqrt(length(wx)),
      sd_bp = 1e4 * A0 * sqrt(max(mean(w * x^2) - mu^2, 0)), p_gain = mean(x > 0),
      pred_bp = 1e4 * (A0 * black_price(S0, K, r1$hedge_vols[h], Ta) - price),
      vega_pred_bp = 1e4 * vega * (r1$hedge_vols[h] - vol_mc))
  }
  tab <- do.call(rbind, rows)
  slope <- vapply(r1$hedge_vols, function(s) {
    d <- tab[tab$hedge_vol == s & tab$freq <= slope_max_freq, ]
    unname(stats::coef(stats::lm(log(sd_bp) ~ log(n_rebal), d))[2])
  }, numeric(1))
  list(table = tab, price_bp = 1e4 * price, price_se_bp = 1e4 * price_se, vol_mc = vol_mc,
       w_mean = mean(w), slope = stats::setNames(slope, r1$hedge_vols))
}
