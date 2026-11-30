#' Log-linear interpolation of discount factors
#'
#' ln P is linear in time between nodes, i.e. forwards are piecewise flat.
#' Before the first node the first DF is returned. Beyond the last node the
#' last segment's instantaneous forward is extended (flat-forward
#' extrapolation), so forwards never drop to zero past the last pillar.
#'
#' @param node_dates Date nodes, strictly increasing
#' @param node_dfs discount factors at the nodes (positive)
#' @param query_dates Date vector to evaluate
#' @param dc_convention day count used as the time axis (default "ACT/365F")
#' @return numeric vector of discount factors
#' @export
interp_log_linear_df <- function(node_dates, node_dfs, query_dates, dc_convention = "ACT/365F") {
  node_dates <- as.Date(node_dates); query_dates <- as.Date(query_dates)
  node_dfs <- as.numeric(node_dfs)
  if (length(node_dates) != length(node_dfs)) stop("node_dates and node_dfs length mismatch")
  if (length(node_dates) < 1L) stop("need at least one node")
  if (anyNA(node_dates) || anyNA(query_dates)) stop("dates must be Date-like and non-missing")
  if (length(node_dates) > 1L && any(diff(node_dates) <= 0)) stop("node_dates must be strictly increasing")
  if (any(!is.finite(node_dfs)) || any(node_dfs <= 0)) stop("node_dfs must be positive and finite")
  t0 <- node_dates[1]
  yf <- function(d) vapply(d, function(x) if (x >= t0) day_count_fraction(t0, x, dc_convention) else -day_count_fraction(x, t0, dc_convention), numeric(1))
  tau <- yf(node_dates); tq <- yf(query_dates)
  ln <- log(node_dfs)
  n <- length(tau)
  if (n == 1L) return(rep(node_dfs[1], length(tq)))
  out <- stats::approx(tau, ln, xout = tq, method = "linear", rule = 2)$y
  right <- tq > tau[n]
  if (any(right)) {
    slope <- (ln[n] - ln[n - 1L]) / (tau[n] - tau[n - 1L])
    out[right] <- ln[n] + slope * (tq[right] - tau[n])
  }
  exp(out)
}
