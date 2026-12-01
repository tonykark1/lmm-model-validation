#' Black-model Greeks for caplets and swaptions, plus generic finite-difference tools
#'
#' @keywords internal
#' @noRd
phi <- function(x) stats::dnorm(x)
#' Phi (internal helper)
#' @keywords internal
#' @noRd
Phi <- function(x) stats::pnorm(x)

#' Caplet (Black) price and Greeks
#' Price = DF * delta * (F*N(d1) - K*N(d2))
#' Delta_F = DF * delta * N(d1)
#' Vega = DF * delta * F * phi(d1) * sqrt(tau)
#' @param F forward
#' @param K strike
#' @param vol Black volatility
#' @param tau expiry in years
#' @param DF discount factor to payment
#' @param delta accrual fraction
#' @export
caplet_black_price_greeks <- function(F, K, vol, tau, DF, delta) {
  if (vol <= 0 || tau <= 0) {
    price <- DF * delta * max(F - K, 0.0)
    return(list(price=price, delta_F=ifelse(F>K, DF*delta, 0.0), vega=0.0, d1=NA_real_))
  }
  s <- vol * sqrt(tau)
  d1 <- (log(F/K) + 0.5*s*s) / s
  d2 <- d1 - s
  price <- DF * delta * (F*Phi(d1) - K*Phi(d2))
  delta_F <- DF * delta * Phi(d1)
  vega <- DF * delta * F * phi(d1) * sqrt(tau)
  list(price=price, delta_F=delta_F, vega=vega, d1=d1)
}

#' Payer swaption (Black) price and Greeks
#' Price = A * (F*N(d1) - K*N(d2)), Delta_F = A*N(d1), Vega = A*F*phi(d1)*sqrt(tau)
#' @param A annuity
#' @param F forward swap rate
#' @param K strike
#' @param vol Black volatility
#' @param tau expiry in years
#' @export
swaption_black_price_greeks <- function(A, F, K, vol, tau) {
  if (vol <= 0 || tau <= 0) {
    price <- A * max(F - K, 0.0)
    return(list(price=price, delta_F=ifelse(F>K, A, 0.0), vega=0.0, d1=NA_real_))
  }
  s <- vol * sqrt(tau)
  d1 <- (log(F/K) + 0.5*s*s) / s
  d2 <- d1 - s
  price <- A * (F*Phi(d1) - K*Phi(d2))
  delta_F <- A * Phi(d1)
  vega <- A * F * phi(d1) * sqrt(tau)
  list(price=price, delta_F=delta_F, vega=vega, d1=d1)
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
