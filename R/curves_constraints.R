#' No-arbitrage checks for discount curves
#' @param nodes data.frame with columns: date, df, tau
#' @param tol numeric tolerance
#' @export
check_no_arbitrage_df <- function(nodes, tol = 1e-10) {
  if (!all(c("date","df","tau") %in% names(nodes))) stop("nodes must have date, df, tau")
  # monotone non-increasing DF
  inc <- which(diff(nodes$df) > tol)
  if (length(inc) > 0) {
    idx <- inc[1]
    stop(sprintf("DF increased between %s and %s", as.character(nodes$date[idx]), as.character(nodes$date[idx+1])))
  }
  invisible(TRUE)
}
