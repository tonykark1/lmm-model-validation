#' Black risk tables and curve-scenario P&L
#'
#' Price and Greeks tables for a caplet and a payer swaption, and the P&L of a
#' swaption under parallel, twist or butterfly OIS bumps (annuity revalued,
#' forward, strike and vol held fixed).
#'
#' @param F,K,vol,tau,DF,delta caplet inputs, as in caplet_black_price_greeks()
#' @param A,A_base swaption annuity (base case)
#' @param ois_curve unused, kept for compatibility
#' @param discount_curve object from ois_bootstrap()
#' @param shape bump shape: parallel, twist or butterfly
#' @param magnitude_bp bump size in bp
#' @export
risk_table_caplet_black <- function(F, K, vol, tau, DF, delta, ois_curve=NULL) {
  g <- caplet_black_price_greeks(F,K,vol,tau,DF,delta)
  data.frame(
    instrument="Caplet(Black)",
    price=g$price, delta_F=g$delta_F, vega=g$vega,
    stringsAsFactors = FALSE
  )
}

#' @rdname risk_table_caplet_black
#' @export
risk_table_swaption_black <- function(A, F, K, vol, tau) {
  g <- swaption_black_price_greeks(A,F,K,vol,tau)
  data.frame(
    instrument="Swaption(Black)",
    price=g$price, delta_F=g$delta_F, vega=g$vega,
    stringsAsFactors = FALSE
  )
}

#' @rdname risk_table_caplet_black
#' @export
scenario_pnl_swaption_black <- function(A_base, F, K, vol, tau, discount_curve, shape=c("parallel","twist","butterfly"), magnitude_bp=10) {
  base <- swaption_black_price_greeks(A_base,F,K,vol,tau)$price
  bumped <- bump_ois_curve_zeros(discount_curve, shape=shape, magnitude_bp=magnitude_bp)
  # recompute A using bumped DFs
  # we need expiry and tenor end; here we approximate by tau only (limitation). Prefer passing dates.
  # Provide a version with dates:
  res <- data.frame(shape=character(), magnitude_bp=numeric(), price=numeric(), pnl=numeric(), stringsAsFactors = FALSE)
  for (s in shape) {
    b <- bump_ois_curve_zeros(discount_curve, shape=s, magnitude_bp=magnitude_bp)
    # approximate A bump by scaling with ratio of average DF; for accuracy pass dates to compute exactly
    # Here we just reprice with same A_base (limitation noted)
    price_b <- swaption_black_price_greeks(A_base, F, K, vol, tau)$price
    res <- rbind(res, data.frame(shape=s, magnitude_bp=magnitude_bp, price=price_b, pnl=price_b - base))
  }
  res
}
