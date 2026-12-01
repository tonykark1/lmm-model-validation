#' Rebonato approximation for LMM swaption vols
#'
#' Freezing the weights at time 0, the forward swap rate is
#'   S(t) ~ sum_i w_i F_i(t),  w_i = delta_i P(0, T_pay_i) / A(0),
#' over the float periods a..b (exact at t = 0 on a single curve, for any
#' fixed-leg frequency). Its Black variance to expiry T_a is
#'   v^2 T_a = sum_ij w_i w_j F_i F_j rho_ij int_0^(T_a) sigma_i sigma_j dt / S0^2.
#'
#' The original coursework version omitted the division by S0^2 (giving a
#' normal, not a Black, variance), carried an extra 1/(1 + delta F) factor in
#' the weights, and mixed a fixed-leg annuity with float accruals. Its test
#' generated targets with the same function, so it could not catch this.
#' @name rebonato
NULL

# time-0 bonds, swap rate and frozen weights on the model's single curve
.lmm_swap_setup <- function(tenor, a, b, fixed_idx, tau_fixed, P0_fix1) {
  P_pay <- P0_fix1 / cumprod(1 + tenor$deltas * tenor$F0)
  P_start <- if (a == 1) P0_fix1 else P_pay[a - 1L]
  A <- sum(tau_fixed * P_pay[fixed_idx])
  idx <- a:b
  w <- tenor$deltas[idx] * P_pay[idx] / A
  list(idx = idx, w = w, A = A, S0 = (P_start - P_pay[b]) / A)
}

# matrix of int_0^{T} sigma_i(t) sigma_j(t) dt for forwards idx
.lmm_vol_cov_integral <- function(vol, idx, T, n_nodes = 64L) {
  if (!is.function(vol)) return(outer(vol[idx], vol[idx]) * T)
  gl <- .gauss_legendre(n_nodes)
  t <- 0.5 * T * (gl$x + 1); wts <- 0.5 * T * gl$w
  S <- matrix(0, length(idx), length(idx))
  for (q in seq_along(t)) { s <- vol(t[q])[idx]; S <- S + wts[q] * outer(s, s) }
  S
}

.gauss_legendre <- function(n) {
  i <- seq_len(n - 1L); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1L)] <- b; J[cbind(i + 1L, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1, ]^2)
}

#' Rebonato Black vol of the payer swaption expiring at T_fix[a] on forwards a..b
#'
#' @param tenor list(T_fix, deltas, F0) (from tenor_from_projection or similar)
#' @param vol numeric vector of constant vols, or function(t) (as in lmm_simulate)
#' @param rho correlation matrix
#' @param fixed_idx,tau_fixed fixed leg (see lmm_fixed_leg); default = float schedule
#' @param P0_fix1 discount factor to the first fixing (as in lmm_simulate)
#' @param a,b first and last forward of the swap (expiry = T_fix[a])
#' @return list(vol, S0, A0)
#' @export
rebonato_swaption_vol <- function(tenor, a, b, vol, rho, fixed_idx = a:b,
                                  tau_fixed = tenor$deltas[fixed_idx], P0_fix1 = 1) {
  sw <- .lmm_swap_setup(tenor, a, b, fixed_idx, tau_fixed, P0_fix1)
  Ta <- tenor$T_fix[a]
  if (Ta <= 0) stop("swaption expiry must be after time 0")
  C <- .lmm_vol_cov_integral(vol, sw$idx, Ta)
  wF <- sw$w * tenor$F0[sw$idx]
  var_T <- sum(outer(wF, wF) * rho[sw$idx, sw$idx] * C) / sw$S0^2
  list(vol = sqrt(var_T / Ta), S0 = sw$S0, A0 = sw$A)
}

#' Map (expiry, tenor) in years to forward indices a..b
#'
#' a = forward whose fixing is closest to the expiry; b = last forward ending
#' no later than T_fix[a] + tenor (one-week slack). Rows that do not fit in the
#' tenor structure get NA.
#' @param tenor tenor structure (T_fix, T_pay)
#' @param expiry_years option expiries in years
#' @param tenor_years swap tenors in years
#' @export
swaption_grid_indices <- function(tenor, expiry_years, tenor_years) {
  g <- expand.grid(expiry = sort(unique(expiry_years)), tenor = sort(unique(tenor_years)))
  g$a <- vapply(g$expiry, function(E) which.min(abs(tenor$T_fix - E)), integer(1))
  g$b <- vapply(seq_len(nrow(g)), function(r) {
    end <- tenor$T_fix[g$a[r]] + g$tenor[r]
    j <- which(tenor$T_pay <= end + 1 / 52)
    if (!length(j) || abs(tenor$T_pay[max(j)] - end) > 1 / 52) NA_integer_ else max(j)
  }, integer(1))
  g
}

#' Parse tenor strings ("5Y", "6M") into years
#' @param x character vector of tenors such as "5Y" or "6M"
#' @export
tenor_years <- function(x) {
  n <- as.numeric(sub("[A-Za-z]+$", "", x)); u <- toupper(sub("^[0-9.]+", "", x))
  n * ifelse(u == "Y", 1, ifelse(u == "M", 1 / 12, NA))
}

#' Calibrate the correlation decay beta to ATM swaption vols
#'
#' Classic split: caplets fix the vols (abcd + k_i), swaptions fix the
#' correlation. rho_ij = exp(-beta |T_i - T_j|); beta minimises the squared
#' Rebonato vol errors.
#' @param quotes data.frame(a, b, vol[, m]) ; m = float periods per fixed coupon
#' @param tenor tenor structure (T_fix, deltas, F0)
#' @param vol vol vector or function, as in lmm_simulate()
#' @param P0_fix1 discount factor to the first fixing
#' @param interval search interval for beta
#' @return list(beta, fit = quotes with model vols, rmse_bp)
#' @export
calibrate_correlation_beta <- function(tenor, quotes, vol, P0_fix1 = 1, interval = c(1e-4, 3)) {
  m <- if (is.null(quotes$m)) rep(1L, nrow(quotes)) else quotes$m
  model_vols <- function(beta) {
    rho <- build_correlation(tenor$T_fix, beta)
    vapply(seq_len(nrow(quotes)), function(r) {
      leg <- lmm_fixed_leg(quotes$a[r], quotes$b[r], tenor$deltas, m[r])
      rebonato_swaption_vol(tenor, quotes$a[r], quotes$b[r], vol, rho, leg$idx, leg$tau, P0_fix1)$vol
    }, numeric(1))
  }
  opt <- stats::optimize(function(beta) sum((model_vols(beta) - quotes$vol)^2), interval, tol = 1e-10)
  quotes$model_vol <- model_vols(opt$minimum)
  list(beta = opt$minimum, fit = quotes, rmse_bp = sqrt(mean((quotes$model_vol - quotes$vol)^2)) * 1e4)
}
