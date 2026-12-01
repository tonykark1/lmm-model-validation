#' No-arbitrage checks for Black smile surfaces
#' Ensures: (i) call price decreasing and convex in K; (ii) total variance non-decreasing in T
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
  # Decreasing in K (finite diff)
  dec <- all(diff(price) <= tol)
  # Convex: second finite diff >= 0
  if (length(price) >= 3) {
    sec <- diff(price, differences=2)
    conv <- all(sec >= -1e-6)
  } else conv <- TRUE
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
