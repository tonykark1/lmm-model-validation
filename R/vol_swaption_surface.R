#' Swaption smile surface via SABR per (expiry, tenor)
#' @details
#' Input quotes: data.frame with columns [expiry, tenor, K, vol] (Black vols)
#' For each (expiry, tenor) pair, calibrate SABR (beta fixed) to strikes K and vols.
#' Provide accessor function to return vol at arbitrary K via SABR.
#' @param quotes data.frame(expiry, tenor, K, vol)
#' @param valuation_date Date
#' @param beta fixed SABR beta
#' @export
build_swaption_sabr_surface <- function(quotes, valuation_date, beta = 0.5) {
  if (!all(c("expiry","tenor","K","vol") %in% names(quotes))) stop("quotes need expiry, tenor, K, vol")
  keys <- unique(quotes[, c("expiry","tenor")])
  params <- data.frame(expiry=character(), tenor=character(), alpha=numeric(), beta=numeric(), rho=numeric(), nu=numeric(), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(keys))) {
    sub <- quotes[quotes$expiry == keys$expiry[i] & quotes$tenor == keys$tenor[i], ]
    # Need forward and expiry in years; compute using OIS and schedule would be ideal; here we approximate using valuation_date to expiry date
    exp_date <- add_tenor(valuation_date, sub$expiry[1])
    Texp <- day_count_fraction(valuation_date, exp_date, "ACT/365F")
    # For forward we need the swap forward. For surface building we can approximate with K nearest ATM
    F <- sub$K[which.min(abs(sub$K - median(sub$K)))]
    fit <- calibrate_sabr(sub$K, sub$vol, F, Texp, beta=beta)
    params <- rbind(params, data.frame(expiry=sub$expiry[1], tenor=sub$tenor[1], alpha=fit$alpha, beta=fit$beta, rho=fit$rho, nu=fit$nu))
  }
  surf <- list(params=params, valuation_date=valuation_date, beta=beta)
  class(surf) <- "swaption_sabr_surface"
  surf
}

#' Get Black vol from SABR surface for a given node and strike
#' @param surface object from build_swaption_sabr_surface()
#' @param expiry,tenor node tenor strings
#' @param K strike
#' @param F forward swap rate
#' @param valuation_date Date
#' @export
swaption_vol_from_surface <- function(surface, expiry, tenor, K, F, valuation_date) {
  stopifnot(inherits(surface, "swaption_sabr_surface"))
  row <- surface$params[surface$params$expiry == expiry & surface$params$tenor == tenor, ]
  if (nrow(row) != 1) stop("Node not found")
  Texp <- day_count_fraction(valuation_date, add_tenor(valuation_date, expiry), "ACT/365F")
  sabr_black_vol(F, K, Texp, alpha=row$alpha, beta=row$beta, rho=row$rho, nu=row$nu)
}
