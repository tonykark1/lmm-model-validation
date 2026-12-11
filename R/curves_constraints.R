#' Sanity checks for discount curves
#'
#' Discount factors must be positive. With `monotone = TRUE` they must also be
#' non-increasing in maturity, which holds only while forward rates are
#' non-negative: under negative rates a rising discount factor is not an
#' arbitrage, so the default does not require it.
#' @param nodes data.frame with columns: date, df, tau
#' @param tol numeric tolerance
#' @param monotone also require non-increasing discount factors
#' @export
check_no_arbitrage_df <- function(nodes, tol = 1e-10, monotone = FALSE) {
  if (!all(c("date","df","tau") %in% names(nodes))) stop("nodes must have date, df, tau")
  if (any(nodes$df <= 0)) stop("discount factors must be positive")
  inc <- which(diff(nodes$df) > tol)
  if (monotone && length(inc) > 0) {
    idx <- inc[1]
    stop(sprintf("DF increased between %s and %s", as.character(nodes$date[idx]), as.character(nodes$date[idx+1])))
  }
  invisible(TRUE)
}
