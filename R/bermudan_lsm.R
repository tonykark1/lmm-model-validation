#' Fixed leg of a swap over forwards e..b
#'
#' Fixed coupons every `m` float periods, counted back from the end `b`;
#' each fixed accrual is the sum of the float accruals it covers.
#' @return list(idx = payment indices, tau = accruals)
#' @export
lmm_fixed_leg <- function(e, b, deltas, m = 1L) {
  n <- b - e + 1L
  if (n %% m != 0) stop(sprintf("swap e=%d..b=%d is not a whole number of fixed periods (m=%d)", e, b, m))
  idx <- seq(e + m - 1L, b, by = m)
  tau <- vapply(idx, function(j) sum(deltas[(j - m + 1L):j]), numeric(1))
  list(idx = idx, tau = tau)
}

#' Bermudan payer swaption by Longstaff-Schwartz on LMM paths
#'
#' Exercise is allowed at the fixing dates T_fix[e], e in `ex_idx`, into the
#' co-terminal swap over forwards e..b. All values are deflated by the
#' simulated numeraire, so the continuation value is the conditional
#' expectation of the deflated future cash flow. The regression uses
#' in-the-money paths only, with basis {1, S, S^2, S^3} in the swap rate.
#'
#' The estimate uses the same paths for regression and valuation, so it is
#' a slightly biased lower-bound-style estimate; see the validation report.
#'
#' @param sim output of lmm_simulate(keep_snapshots = TRUE)
#' @param ex_idx exercise indices (increasing)
#' @param b last forward of the underlying swap
#' @param K strike
#' @param m fixed coupon every m float periods
#' @return list(price, se, exercise_share)
#' @export
price_bermudan_lsm <- function(sim, ex_idx, b, K, m = 1L) {
  if (is.null(sim$snapshots)) stop("Bermudan pricing needs keep_snapshots = TRUE")
  ex_idx <- sort(as.integer(ex_idx))
  n <- sim$n_paths
  cf <- rep(0, n)
  ex_time <- rep(NA_integer_, n)
  for (e in rev(ex_idx)) {
    leg <- lmm_fixed_leg(e, b, sim$deltas, m)
    P <- .lmm_bonds(sim$snapshots[[e]], sim$deltas, e, b)
    if (b == e) P <- matrix(P, ncol = 1)
    A <- as.numeric(P[, leg$idx - e + 1L, drop = FALSE] %*% leg$tau)
    float <- 1 - P[, ncol(P)]
    S <- float / A
    ex_val <- pmax(float - K * A, 0) / sim$numeraire[, e]
    itm <- which(ex_val > 0)
    if (e == max(ex_idx)) {
      exercise <- itm
    } else if (length(itm) > 10) {
      x <- (S[itm] - K) / max(stats::sd(S[itm]), 1e-12)
      X <- cbind(1, x, x^2, x^3)
      coef <- qr.solve(X, cf[itm])
      cont <- as.numeric(X %*% coef)
      exercise <- itm[ex_val[itm] > cont]
    } else {
      exercise <- itm[ex_val[itm] > mean(cf)]
    }
    cf[exercise] <- ex_val[exercise]
    ex_time[exercise] <- e
  }
  est <- .lmm_mc_estimate(sim, cf)
  c(est, list(exercise_share = table(factor(ex_time, levels = ex_idx)) / n))
}
