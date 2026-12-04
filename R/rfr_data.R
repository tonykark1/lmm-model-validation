#' Daily euro short-term rate (ESTR) fixings shipped with the package
#'
#' Source: ECB Data Portal, series EST.B.EU000A2X2A25.WT; see
#' inst/extdata/estr/SOURCE.md.
#' @return data.frame(date, estr) with estr as a decimal rate
#' @export
estr_fixings <- function() {
  f <- system.file("extdata", "estr", "estr_daily.csv", package = "rateslmm")
  if (!nzchar(f)) f <- file.path("inst", "extdata", "estr", "estr_daily.csv")
  d <- utils::read.csv(f); d$date <- as.Date(d$date); d$estr <- d$estr / 100; d
}

#' Compounded overnight rate over a period, in arrears
#'
#' Daily compounding, ACT/360: each fixing applies for the calendar days until
#' the next fixing date. Fixings after the last available one, or a forecast
#' supplied as `flat_after`, fill the rest of the period.
#' @param fix data.frame(date, estr) from estr_fixings()
#' @param start,end period start and end (Date); the period accrues [start, end)
#' @param known_until use only fixings dated before this date; the rate on the
#'   last known date is held flat afterwards (default: use every fixing)
#' @return the annualised simple compounded rate
#' @export
compound_overnight <- function(fix, start, end, known_until = end) {
  days <- seq(start, end - 1, by = "day")
  idx <- findInterval(as.numeric(days), as.numeric(fix$date))   # latest fixing on or before each day
  if (any(idx == 0)) stop("period starts before the first fixing")
  r <- fix$estr[idx]
  future <- days >= known_until
  if (any(future)) r[future] <- fix$estr[max(which(fix$date < known_until))]
  (prod(1 + r / 360) - 1) * 360 / length(days)
}

#' How the uncertainty of a compounded rate decays through its accrual period
#'
#' For overlapping periods of `months` months starting on the first calendar day
#' of each month, the rate is forecast on each elapsed fraction f of the
#' period from the fixings known so far, with the latest fixing held flat for
#' the rest. The error against the realized compounded rate measures what is
#' still unknown. The forward market model with linear vol decay predicts that
#' its standard deviation falls like (1 - f)^(3/2); a forward that kept full
#' vol to the end of the period would fall like (1 - f)^(1/2).
#' @param fix data.frame(date, estr) from estr_fixings()
#' @param months period length in months
#' @param fractions elapsed fractions of the period
#' @return list(errors = periods x fractions matrix in decimal rate,
#'   periods = data.frame(start, end, realized, start_fixing), fractions)
#' @export
estr_accrual_study <- function(fix, months = 3L, fractions = seq(0, 1, by = 0.1)) {
  first <- as.Date(format(min(fix$date) + 31, "%Y-%m-01"))
  starts <- seq(first, max(fix$date), by = "month")
  ends <- as.Date(vapply(starts, function(s) as.numeric(seq(s, by = paste(months, "months"), length.out = 2)[2]),
                         numeric(1)), origin = "1970-01-01")
  ok <- ends <= max(fix$date) + 1
  starts <- starts[ok]; ends <- ends[ok]
  err <- matrix(NA_real_, length(starts), length(fractions))
  realized <- start_fix <- numeric(length(starts))
  for (p in seq_along(starts)) {
    realized[p] <- compound_overnight(fix, starts[p], ends[p])
    start_fix[p] <- fix$estr[max(which(fix$date < starts[p]))]
    n <- as.numeric(ends[p] - starts[p])
    for (m in seq_along(fractions)) {
      cut <- starts[p] + round(fractions[m] * n)
      err[p, m] <- realized[p] - compound_overnight(fix, starts[p], ends[p], known_until = cut)
    }
  }
  list(errors = err, fractions = fractions,
       periods = data.frame(start = starts, end = ends, realized = realized, start_fixing = start_fix))
}
