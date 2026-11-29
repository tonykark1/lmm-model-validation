#' Piecewise log-linear interpolation on discount factors
#'
#' Interpolates ln(DF) linearly over time fractions.
#' @param dates vector of Date nodes (strictly increasing)
#' @param dfs numeric vector of discount factors (same length)
#' @param query_dates vector of Date at which to interpolate
#' @param dc_convention day count for time measure (default "ACT/365F")
#' @return numeric vector of interpolated DF
#' @export
# Log-linear interpolation on discount factors with safe clamping at ends
interp_log_linear_df <- function(node_dates, node_dfs, query_dates, dc_convention = "ACT/365F") {
  stopifnot(length(node_dates) == length(node_dfs))
  o <- order(node_dates)
  node_dates <- as.Date(node_dates[o]); node_dfs <- as.numeric(node_dfs[o])
  
  # convert to year fractions from the first node (or valuation date if you pass it)
  t0 <- node_dates[1]
  tau <- vapply(node_dates, function(x) day_count_fraction(t0, x, dc_convention), numeric(1))
  ln_df <- log(pmax(node_dfs, .Machine$double.eps))
  
  res <- numeric(length(query_dates))
  for (k in seq_along(query_dates)) {
    qd <- as.Date(query_dates[k])
    tq <- day_count_fraction(t0, qd, dc_convention)
    
    # clamp below first / above last
    if (tq <= tau[1] + 1e-12) { res[k] <- exp(ln_df[1]); next }
    if (tq >= tau[length(tau)] - 1e-12) { res[k] <- exp(ln_df[length(ln_df)]); next }
    
    # find bracketing interval
    n <- max(which(tau <= tq))
    # safety
    n <- min(max(n, 1), length(tau) - 1)
    w <- (tq - tau[n]) / max(tau[n+1] - tau[n], 1e-12)
    res[k] <- exp(ln_df[n] + (ln_df[n+1] - ln_df[n]) * w)
  }
  res
}
