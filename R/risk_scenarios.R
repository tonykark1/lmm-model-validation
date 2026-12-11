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
