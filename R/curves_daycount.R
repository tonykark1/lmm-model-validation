#' Day count fraction between two dates
#'
#' Supported conventions: "ACT/360", "ACT/365F", "30E/360"
#'
#' @param start Date start
#' @param end Date end
#' @param convention character
#' @return numeric year fraction
#' @export
day_count_fraction <- function(start, end, convention = "ACT/360") {
  if (!inherits(start, "Date") || !inherits(end, "Date")) stop("start/end must be Date")
  if (!is.character(convention) || length(convention) != 1L) stop("convention must be scalar character")
  if (end < start) stop("end < start")
  if (convention == "ACT/360") {
    return(as.numeric(end - start) / 360.0)
  } else if (convention == "ACT/365F") {
    return(as.numeric(end - start) / 365.0)
  } else if (convention == "30E/360") {
    y1 <- as.integer(format(start, "%Y")); m1 <- as.integer(format(start, "%m")); d1 <- as.integer(format(start, "%d"))
    y2 <- as.integer(format(end,   "%Y")); m2 <- as.integer(format(end,   "%m")); d2 <- as.integer(format(end,   "%d"))
    d1 <- min(d1, 30L); d2 <- min(d2, 30L)
    return(((y2 - y1) * 360 + (m2 - m1) * 30 + (d2 - d1)) / 360.0)
  } else {
    stop(sprintf("Unsupported convention: %s", convention))
  }
}
