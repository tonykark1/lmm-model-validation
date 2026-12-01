#' Caps: caplet membership, ATM strikes, prices
#'
#' A cap with maturity M (years) contains caplets i with T_fix[i] >= first
#' fixing kept (the first, already-fixing period is excluded, as in the
#' market) and T_pay[i] <= M. Its ATM strike is the forward swap rate over
#' those periods on the float schedule: sum(delta P F) / sum(delta P).
#'
#' @param tenor list with T_fix, T_pay, deltas, F0 (see tenor_from_projection)
#' @param P_pay discount factors at T_pay
#' @param M cap maturity in years
#' @param K strike
#' @param vols per-caplet Black vols, or one flat cap vol
#' @param caplet_vols per-caplet Black vols
#' @param maturities cap maturities in years
#' @param strikes cap strikes (NULL = ATM)
#' @param skip_first exclude the first (already fixing) caplet
#' @name caps
NULL

.cap_members <- function(tenor, M, skip_first = TRUE) {
  first <- if (skip_first) 2L else 1L
  idx <- which(seq_along(tenor$T_fix) >= first & tenor$T_pay <= M + 1 / 52)  # 1-week slack for the spot lag
  if (!length(idx)) stop(sprintf("cap %.2fy contains no caplets", M))
  idx
}

#' ATM strike of a cap
#' @rdname caps
#' @export
cap_atm_strike <- function(tenor, P_pay, M, skip_first = TRUE) {
  i <- .cap_members(tenor, M, skip_first)
  sum(tenor$deltas[i] * P_pay[i] * tenor$F0[i]) / sum(tenor$deltas[i] * P_pay[i])
}

#' Cap price from per-caplet Black vols (a scalar vol = flat cap vol)
#' @rdname caps
#' @export
cap_price <- function(tenor, P_pay, M, K, vols, skip_first = TRUE) {
  i <- .cap_members(tenor, M, skip_first)
  v <- if (length(vols) == 1L) rep(vols, length(i)) else vols[i]
  sum(vapply(seq_along(i), function(m) {
    j <- i[m]; P_pay[j] * tenor$deltas[j] * black_price(tenor$F0[j], K, v[m], tenor$T_fix[j])
  }, numeric(1)))
}

#' Flat cap vols from caplet vols (to build quotes from a known caplet curve)
#' @rdname caps
#' @export
cap_flat_vols <- function(tenor, P_pay, caplet_vols, maturities, strikes = NULL, skip_first = TRUE) {
  vapply(seq_along(maturities), function(m) {
    M <- maturities[m]
    K <- if (is.null(strikes)) cap_atm_strike(tenor, P_pay, M, skip_first) else strikes[m]
    target <- cap_price(tenor, P_pay, M, K, caplet_vols, skip_first)
    stats::uniroot(function(s) cap_price(tenor, P_pay, M, K, s, skip_first) - target,
                   c(1e-4, 3), tol = 1e-14)$root
  }, numeric(1))
}

#' Strip caplet vols from flat cap vols
#'
#' Caps are processed by maturity. Caplets already covered by a shorter cap
#' keep their stripped vols; the new caplets of each cap share one vol,
#' solved so the cap reprices at its own strike. This assumes no smile
#' (caplet vols do not depend on strike) and piecewise-constant caplet vols
#' between cap maturities.
#'
#' @param caps data.frame(maturity, vol[, strike]); missing strike = ATM
#' @param tenor tenor structure (T_fix, T_pay, deltas, F0)
#' @param P_pay discount factors at the payment dates
#' @param skip_first exclude the first (already fixing) caplet
#' @return data.frame(i, T_fix, vol) for every caplet (NA when not covered),
#'   with attribute "strikes"
#' @export
strip_caplet_vols <- function(tenor, P_pay, caps, skip_first = TRUE) {
  caps <- caps[order(caps$maturity), ]
  N <- length(tenor$T_fix)
  vols <- rep(NA_real_, N)
  strikes <- numeric(nrow(caps))
  for (m in seq_len(nrow(caps))) {
    M <- caps$maturity[m]
    i <- .cap_members(tenor, M, skip_first)
    K <- if (!is.null(caps$strike) && is.finite(caps$strike[m])) caps$strike[m] else cap_atm_strike(tenor, P_pay, M, skip_first)
    strikes[m] <- K
    target <- cap_price(tenor, P_pay, M, K, caps$vol[m], skip_first)
    new <- i[is.na(vols[i])]
    if (!length(new)) stop(sprintf("cap %.2fy adds no new caplets", M))
    gap <- function(x) { v <- vols; v[new] <- x; cap_price(tenor, P_pay, M, K, v, skip_first) - target }
    vols[new] <- stats::uniroot(gap, c(1e-4, 3), tol = 1e-14)$root
  }
  structure(data.frame(i = seq_len(N), T_fix = tenor$T_fix, vol = vols), strikes = strikes)
}
