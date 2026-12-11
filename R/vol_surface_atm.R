#' ATM Swaption Surface utilities (Black vols)
#'
#' Stores and interpolates ATM Black vols for swaptions defined by expiry and tenor.
#' Expects a data.frame with columns: expiry, tenor, vol
#'  - expiry, tenor as tenor strings like "1Y","2Y","6M","5Y"
#'  - vol as decimal (e.g., 0.20 for 20 percent)
#' Provides:
#'  - parse to Date-based expiries relative to valuation_date
#'  - grid accessors and simple bilinear interpolation on year fractions
#'
#' @param quotes data.frame(expiry, tenor, vol)
#' @param valuation_date Date
#' @export
build_atm_surface <- function(quotes, valuation_date) {
  if (!is.data.frame(quotes) || !all(c("expiry","tenor","vol") %in% names(quotes))) stop("quotes need expiry, tenor, vol")
  if (!inherits(valuation_date, "Date")) stop("valuation_date must be Date")
  # convert expiry to dates (from valuation to adjusted spot of expiry? Use calendar add_tenor)
  exp_dates <- as.Date(vapply(quotes$expiry, function(x) add_tenor(valuation_date, x), valuation_date))
  quotes$expiry_date <- exp_dates
  quotes$expiry_tau <- sapply(exp_dates, function(d) day_count_fraction(valuation_date, d, "ACT/365F"))
  # tenor as years (rough): add from expiry_date
  mat_dates <- as.Date(vapply(seq_len(nrow(quotes)), function(i) add_tenor(quotes$expiry_date[i], quotes$tenor[i]), valuation_date))
  quotes$mat_date <- mat_dates
  quotes$tenor_tau <- sapply(seq_len(nrow(quotes)), function(i) day_count_fraction(quotes$expiry_date[i], quotes$mat_date[i], "ACT/365F"))
  # No-arb sanity: vols > 0
  if (any(quotes$vol <= 0)) stop("Non-positive vols in ATM surface")
  structure(list(data=quotes, valuation_date=valuation_date), class="atm_surface")
}

#' Bilinear interpolation of vol on (expiry_tau, tenor_tau)
#'
#' Interpolates linearly in expiry and in tenor between the surrounding grid
#' points, and holds the vol flat outside the quoted range. Needs a full
#' rectangular grid of quotes; otherwise it stops.
#' @param surf object from build_atm_surface()
#' @param expiry_date option expiry Date
#' @param tenor_end_date swap end Date
#' @export
atm_vol <- function(surf, expiry_date, tenor_end_date) {
  stopifnot(inherits(surf, "atm_surface"))
  q <- surf$data
  e <- day_count_fraction(surf$valuation_date, expiry_date, "ACT/365F")
  t <- day_count_fraction(expiry_date, tenor_end_date, "ACT/365F")
  hit <- which(abs(q$expiry_tau - e) < 1e-10 & abs(q$tenor_tau - t) < 1e-10)
  if (length(hit) == 1L) return(q$vol[hit])        # a quoted point is returned as quoted
  # grid by quote labels: year fractions of the same label differ slightly across dates
  ex <- tapply(q$expiry_tau, q$expiry, mean); tn <- tapply(q$tenor_tau, q$tenor, mean)
  ex <- sort(ex); tn <- sort(tn)
  V <- matrix(NA_real_, length(ex), length(tn), dimnames = list(names(ex), names(tn)))
  V[cbind(match(q$expiry, names(ex)), match(q$tenor, names(tn)))] <- q$vol
  if (anyNA(V)) stop("atm_vol needs a full expiry x tenor grid of quotes")
  w <- function(g, x) {                     # bracketing indices and weight, flat outside
    x <- min(max(x, g[1]), g[length(g)]); i <- max(1L, min(findInterval(x, g), length(g) - 1L))
    if (length(g) == 1L) return(c(1, 1, 0))
    c(i, i + 1L, (x - g[i]) / (g[i + 1L] - g[i]))
  }
  a <- w(unname(ex), e); b <- w(unname(tn), t)
  (1 - a[3]) * ((1 - b[3]) * V[a[1], b[1]] + b[3] * V[a[1], b[2]]) +
    a[3] * ((1 - b[3]) * V[a[2], b[1]] + b[3] * V[a[2], b[2]])
}
