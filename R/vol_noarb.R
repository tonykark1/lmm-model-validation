#' No-arbitrage checks for Black smile surfaces
#' Checks that Black call prices are decreasing and convex in strike, using
#' slopes between neighbouring strikes so unequal spacing is handled.
#' @param strikes strikes
#' @param vols Black vols at the strikes
#' @param F forward
#' @param tau expiry in years
#' @param tol tolerance
#' @export
check_smile_noarb <- function(strikes, vols, F, tau, tol=1e-8) {
  # Price vector under Black
  s <- vols * sqrt(tau)
  price <- sapply(seq_along(strikes), function(i) {
    if (s[i] <= 0) return(max(F - strikes[i], 0))
    d1 <- (log(F/strikes[i]) + 0.5*s[i]^2)/s[i]; d2 <- d1 - s[i]
    F*pnorm(d1) - strikes[i]*pnorm(d2)
  })
  o <- order(strikes); price <- price[o]; slope <- diff(price) / diff(strikes[o])
  dec <- all(slope <= tol)                        # decreasing in K
  conv <- all(diff(slope) >= -tol)                # convex: slopes non-decreasing (any strike spacing)
  list(monotone=dec, convex=conv)
}

#' Calendar no-arbitrage: total variance should be increasing with expiry
#' @param vols_by_expiry ATM vols by expiry
#' @param taus expiries in years
#' @export
check_calendar_noarb <- function(vols_by_expiry, taus) {
  tv <- (vols_by_expiry**2) * taus
  all(diff(tv) >= -1e-8)
}
