#' Black price and Greeks for caplets and payer swaptions
#'
#' Both are a Black call on a forward times a scale: DF * delta for a caplet,
#' the annuity A for a swaption. Price = scale * (F N(d1) - K N(d2)),
#' Delta_F = scale * N(d1), Vega = scale * F phi(d1) sqrt(tau).
#' @param F forward (caplet) or forward swap rate (swaption)
#' @param K strike
#' @param vol Black volatility
#' @param tau expiry in years
#' @param DF discount factor to payment
#' @param delta accrual fraction
#' @param A annuity
#' @return list(price, delta_F, vega, d1)
#' @export
caplet_black_price_greeks <- function(F, K, vol, tau, DF, delta) .black_greeks(DF * delta, F, K, vol, tau)

#' @rdname caplet_black_price_greeks
#' @export
swaption_black_price_greeks <- function(A, F, K, vol, tau) .black_greeks(A, F, K, vol, tau)

.black_greeks <- function(scale, F, K, vol, tau) {
  if (vol <= 0 || tau <= 0)
    return(list(price = scale * max(F - K, 0), delta_F = if (F > K) scale else 0, vega = 0, d1 = NA_real_))
  s <- vol * sqrt(tau); d1 <- (log(F / K) + 0.5 * s^2) / s
  list(price = scale * (F * stats::pnorm(d1) - K * stats::pnorm(d1 - s)), delta_F = scale * stats::pnorm(d1),
       vega = scale * F * stats::dnorm(d1) * sqrt(tau), d1 = d1)
}

#' Central finite-difference with common random numbers (if fun uses set.seed inside)
#' @param fun function of one numeric argument
#' @param x point of evaluation
#' @param eps bump size
#' @export
fd_central <- function(fun, x, eps) {
  f1 <- fun(x + eps)
  f2 <- fun(x - eps)
  (f1 - f2) / (2*eps)
}

#' Generic price-Greeks via finite differences on scalar input x
#' @param fun function(x) returning price
#' @param x scalar
#' @param eps step size
#' @export
fd_price_delta <- function(fun, x, eps=1e-4) {
  p0 <- fun(x)
  d1 <- fd_central(fun, x, eps)
  list(price=p0, delta=d1)
}
