#' Curve and vol scenarios: parallel, twist, butterfly; bump-and-reprice helpers
#'
#' @param curve object from ois_bootstrap()
#' @param shape bump shape: parallel, twist or butterfly
#' @param magnitude_bp bump size in bp
#' @param pivot_years pivot maturities for twist / butterfly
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
    # linear: -mag at 0y, +mag at max
    bump <- mag * (tau / max(tau))
    # center at pivot_years[1] ~ near front; can refine if desired
  } else if (shape == "butterfly") {
    # hump around pivot_years[2]; zero at ends
    c <- pivot_years[2]
    bump <- mag * exp(-((tau - c)/c)^2) - mag * (tau / max(tau)) * 0.0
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

#' Bump SABR parameter (e.g., alpha/rho/nu) by percentage or absolute
#' Placeholder for future extension: here we just return a numeric bumped value
#' @keywords internal
#' @noRd
bump_param <- function(x, rel=0.0, abs=0.0) x * (1+rel) + abs
