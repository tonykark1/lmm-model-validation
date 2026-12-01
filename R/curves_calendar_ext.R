#' @param path CSV file with a `date` column (ISO dates)
#' @rdname calendar
#' @export
load_holidays <- function(path) {
  if (!file.exists(path)) stop(sprintf("Holiday file not found: %s", path))
  as.Date(read.csv(path, stringsAsFactors = FALSE)$date)
}

#' @param convention roll convention: "F" following, "MF" modified following, "P" preceding, "MP" modified preceding
#' @rdname calendar
#' @export
adjust_date <- function(d, holidays, convention=c("F","MF","P","MP")) {
  convention <- match.arg(convention)
  if (is_business_day(d, holidays)) return(d)
  if (convention %in% c("F","MF")) {
    dd <- d
    repeat {
      dd <- dd + 1
      if (is_business_day(dd, holidays)) break
    }
    # Modified Following: if month changed, go backward
    if (convention == "MF" && format(dd, "%m") != format(d, "%m")) {
      dd <- d
      repeat {
        dd <- dd - 1
        if (is_business_day(dd, holidays)) break
      }
    }
    return(dd)
  } else {
    # Preceding
    dd <- d
    repeat {
      dd <- dd - 1
      if (is_business_day(dd, holidays)) break
    }
    if (convention == "MP" && format(dd, "%m") != format(d, "%m")) {
      dd <- d
      repeat {
        dd <- dd + 1
        if (is_business_day(dd, holidays)) break
      }
    }
    return(dd)
  }
}

#' Advance by business days
#' @keywords internal
#' @noRd
advance_bdays <- function(d, n, holidays) {
  step <- ifelse(n>=0, 1, -1)
  k <- 0
  dd <- d
  while (k != n) {
    dd <- dd + step
    if (is_business_day(dd, holidays)) k <- k + step
  }
  dd
}
