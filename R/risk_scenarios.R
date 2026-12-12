#' Bump the zero rates of an OIS curve: parallel, twist or butterfly
#'
#' @param curve object from ois_bootstrap()
#' @param shape bump shape: parallel, twist or butterfly
#' @param magnitude_bp bump size in bp
#' @param pivot_years pivot maturities; the butterfly hump is centred on the second
#' @export
bump_ois_curve_zeros <- function(curve, shape=c("parallel","twist","butterfly"), magnitude_bp=1.0, pivot_years=c(1,10)) {
  shape <- match.arg(shape)
  nodes <- curve$nodes
  tau <- nodes$tau
  bump <- rep(0.0, length(tau))
  mag <- magnitude_bp / 1e4
  if (shape == "parallel") {
    bump <- mag
  } else if (shape == "twist") {
    bump <- mag * (tau / max(tau))          # 0 at the short end, +mag at the longest node
  } else if (shape == "butterfly") {
    c <- pivot_years[2]                      # Gaussian hump centred on pivot_years[2]
    bump <- mag * exp(-((tau - c) / c)^2)
  }
  bumped <- curve
  bumped$nodes$zero <- nodes$zero + bump
  bumped$nodes$df <- exp(-bumped$nodes$zero * bumped$nodes$tau)
  # rebuild interpolator closure
  bumped$interpolate <- (function(dates, dfs, dc) {
    function(qd) interp_log_linear_df(dates, dfs, qd, dc_convention = dc)
  })(bumped$nodes$date, bumped$nodes$df, curve$meta$dc_for_time)
  bumped
}

#' Swaption P&L under curve scenarios, by full revaluation
#'
#' Bumps the OIS zero curve with bump_ois_curve_zeros() and reprices a
#' European swaption on the bumped curve. The annuity and the forward swap
#' rate are both rebuilt from the bumped discount factors (single-curve:
#' F = (P(T0) - P(Tn)) / A); strike, expiry and Black vol are held fixed.
#' The P&L is the bumped price minus the base price, per unit notional.
#' @param discount_curve object from ois_bootstrap()
#' @param valuation_date Date of the curve
#' @param expiry,tenor option expiry and swap tenor, as tenor strings ("2Y", "5Y")
#' @param vol Black vol of the swaption
#' @param K strike; NULL for at the money on the base curve
#' @param payer TRUE for a payer swaption, FALSE for a receiver
#' @param fixed_freq,fixed_dcc fixed-leg frequency and day count
#' @param shapes bump shapes passed to bump_ois_curve_zeros()
#' @param bumps_bp bump sizes in bp
#' @return data.frame(shape, bump_bp, forward, annuity, price, pnl); price and
#'   pnl per unit notional
#' @export
scenario_pnl_swaption <- function(discount_curve, valuation_date, expiry, tenor, vol, K = NULL, payer = TRUE,
                                  fixed_freq = "1Y", fixed_dcc = "30E/360",
                                  shapes = c("parallel", "twist", "butterfly"), bumps_bp = c(-50, -25, -10, 10, 25, 50)) {
  T0 <- add_tenor(valuation_date, expiry)
  dates <- make_schedule(T0, add_tenor(T0, tenor), fixed_freq)
  acc <- vapply(seq_along(dates)[-1], function(i) day_count_fraction(dates[i - 1], dates[i], fixed_dcc), numeric(1))
  tau <- day_count_fraction(valuation_date, T0, "ACT/365F")
  swap <- function(curve) {
    P <- curve$interpolate(dates); A <- sum(acc * P[-1])
    c(forward = (P[1] - P[length(P)]) / A, annuity = A)
  }
  b0 <- swap(discount_curve)
  if (is.null(K)) K <- b0[["forward"]]
  price <- function(s) s[["annuity"]] * black_price(s[["forward"]], K, vol, tau, call = payer)
  p0 <- price(b0)
  do.call(rbind, lapply(shapes, function(sh) do.call(rbind, lapply(bumps_bp, function(m) {
    s <- swap(bump_ois_curve_zeros(discount_curve, shape = sh, magnitude_bp = m))
    data.frame(shape = sh, bump_bp = m, forward = s[["forward"]], annuity = s[["annuity"]],
               price = price(s), pnl = price(s) - p0)
  }))))
}
