#' Standard normal CDF / PDF
#' @keywords internal
#' @noRd
norm_cdf <- function(x) stats::pnorm(x)
#' norm_pdf (internal helper)
#' @keywords internal
#' @noRd
norm_pdf <- function(x) stats::dnorm(x)

#' Black (lognormal) option price on a forward, undiscounted
#'
#' @param call TRUE for call (caplet / payer), FALSE for put
#' @param F forward
#' @param K strike
#' @param vol Black (lognormal) volatility
#' @param T expiry in years
#' @export
black_price <- function(F, K, vol, T, call = TRUE) {
  if (vol <= 0 || T <= 0) {
    return(if (call) pmax(F - K, 0) else pmax(K - F, 0))
  }
  s <- vol * sqrt(T)
  d1 <- (log(F / K) + 0.5 * s * s) / s
  d2 <- d1 - s
  if (call) F * norm_cdf(d1) - K * norm_cdf(d2) else K * norm_cdf(-d2) - F * norm_cdf(-d1)
}

#' Bachelier (normal) option price on a forward, undiscounted
#'
#' @param vol_n normal (absolute) volatility, e.g. 0.0080 for 80bp
#' @param F forward (may be negative)
#' @param K strike (may be negative)
#' @param T expiry in years
#' @param call TRUE for a call, FALSE for a put
#' @export
bachelier_price <- function(F, K, vol_n, T, call = TRUE) {
  if (vol_n <= 0 || T <= 0) {
    return(if (call) pmax(F - K, 0) else pmax(K - F, 0))
  }
  s <- vol_n * sqrt(T)
  d <- (F - K) / s
  if (call) (F - K) * norm_cdf(d) + s * norm_pdf(d) else (K - F) * norm_cdf(-d) + s * norm_pdf(d)
}

#' Black payer swaption price with annuity A
#' @param A annuity (PV01 of the fixed leg)
#' @param F forward swap rate
#' @param K strike
#' @param vol Black volatility
#' @param tau expiry in years
#' @export
black_swaption_price <- function(A, F, K, vol, tau) {
  A * black_price(F, K, vol, tau, call = TRUE)
}

#' Implied Black vol of a payer swaption price
#'
#' Returns NA when the price lies outside the no-arbitrage range for
#' vols in [1e-6, 5] (instead of silently returning a boundary value).
#' @param price payer swaption price
#' @param A annuity
#' @param F forward swap rate
#' @param K strike
#' @param tau expiry in years
#' @param lower,upper volatility search bracket
#' @export
implied_vol_black <- function(price, A, F, K, tau, lower = 1e-6, upper = 5) {
  obj <- function(v) black_swaption_price(A, F, K, v, tau) - price
  f_lo <- obj(lower); f_hi <- obj(upper)
  if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo * f_hi > 0) return(NA_real_)
  stats::uniroot(obj, lower = lower, upper = upper, tol = 1e-14, maxiter = 500)$root
}
