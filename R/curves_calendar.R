#' Minimal business-day calendar utilities
#' @export
is_weekend <- function(d) {
  if (!inherits(d, "Date")) stop("d must be Date")
  wd <- as.POSIXlt(d)$wday
  return(wd == 0L || wd == 6L) # Sunday=0, Saturday=6
}

#' @export
is_business_day <- function(d, holidays = as.Date(character())) {
  if (!inherits(d, "Date")) stop("d must be Date")
  !(is_weekend(d) || d %in% holidays)
}

#' Following adjustment
#' @export
adjust_following <- function(d, holidays = as.Date(character())) {
  if (!inherits(d, "Date")) stop("d must be Date")
  while (!is_business_day(d, holidays)) d <- d + 1
  d
}

#' Advance business days
#' @export
advance_business_days <- function(d, n = 0L, holidays = as.Date(character())) {
  if (!inherits(d, "Date")) stop("d must be Date")
  if (!is.numeric(n) || length(n) != 1L) stop("n must be scalar integer")
  step <- ifelse(n >= 0, 1, -1)
  moved <- 0L
  cur <- d
  while (moved != n) {
    cur <- cur + step
    if (is_business_day(cur, holidays)) moved <- moved + step
  }
  cur
}

#' Parse tenor strings like "1D","1W","3M","6M","1Y"
#' @export
# helper: last day of month
.last_day_of_month <- function(d) {
  d1 <- as.Date(format(d, "%Y-%m-01"))
  as.Date(seq(d1, by = "1 month", length.out = 2)[2]) - 1
}

# add_tenor with EOM rule:
# - If the start date is the last day of its month, land on the last day of the target month.
# - Otherwise, clamp the day to the target month's maximum (e.g., Jan 30 + 1M -> Feb 29/28).
add_tenor <- function(d, tenor) {
  stopifnot(inherits(d, "Date"))
  tenor <- toupper(trimws(tenor))
  re <- "^([0-9]+)\\s*([DWMY])$"
  m <- regexec(re, tenor); p <- regmatches(tenor, m)[[1]]
  if (length(p) != 3) stop("Bad tenor: ", tenor)
  n <- as.integer(p[2]); u <- p[3]
  
  if (u == "D") return(d + n)
  if (u == "W") return(d + 7L * n)
  
  if (u == "M" || u == "Y") {
    months_to_add <- if (u == "M") n else 12L * n
    start_eom <- (d == .last_day_of_month(d))
    y <- as.integer(format(d, "%Y")); mth <- as.integer(format(d, "%m")); dom <- as.integer(format(d, "%d"))
    total_m <- (y * 12L + (mth - 1L)) + months_to_add
    y2 <- total_m %/% 12L; m2 <- (total_m %% 12L) + 1L
    first_of_target <- as.Date(sprintf("%04d-%02d-01", y2, m2))
    if (start_eom) {
      return(.last_day_of_month(first_of_target))
    } else {
      # clamp day to month length
      ld <- .last_day_of_month(first_of_target)
      tgt_day <- min(dom, as.integer(format(ld, "%d")))
      return(as.Date(sprintf("%04d-%02d-%02d", y2, m2, tgt_day)))
    }
  }
  stop("Unsupported tenor unit: ", u)
}

#' Regular schedule from `start` to `end` in steps of `freq`
#'
#' Dates are generated from the start date (start + k*freq), not by chaining
#' single steps, so month-end clamping does not drift (Jan-31 + 2M = Mar-31,
#' not Mar-28). The last date is always `end`; a short final stub is kept.
#' Dates are unadjusted (no business-day roll).
#' @return Date vector starting with `start` and ending with `end`
#' @export
make_schedule <- function(start, end, freq) {
  stopifnot(inherits(start, "Date"), inherits(end, "Date"))
  if (end <= start) stop("make_schedule: end must be after start")
  p <- regmatches(toupper(freq), regexec("^([0-9]+) *([DWMY])$", toupper(freq)))[[1]]
  if (length(p) != 3) stop("Bad frequency: ", freq)
  n <- as.integer(p[2]); u <- p[3]
  out <- list(start); k <- 1L
  repeat {
    nxt <- add_tenor(start, paste0(k * n, u))
    if (nxt >= end) break
    out[[length(out) + 1L]] <- nxt
    k <- k + 1L
  }
  out[[length(out) + 1L]] <- end
  do.call(c, out)
}
