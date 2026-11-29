#' Bermudan payer swaption via Longstaff–Schwartz (LSM) under LMM paths
#'
#' Exercise only allowed on a subset of reset dates (indices ex_idx), with underlying
#' swap from i0 (first exercise index) to jN (last payment index). We use deterministic
#' OIS discount factors for weights/annuity and discount to time 0; state is proxied by
#' the **simulated swap rate** S_t built from current forward vector at exercise time t.
#'
#' @param sim_snap list from lmm_simulate_snapshots()
#' @param ex_idx integer vector of exercise indices (subset of i0..jN)
#' @param jN last forward/payment index of the underlying swap
#' @param K strike
#' @param discount_curve OIS discount curve (from ois_bootstrap)
#' @param pay_dates vector of payment dates T_{k+1}
#' @param alphas vector of accrual year fractions alpha_k
#' @return numeric Bermudan price (time-0)
#' @export
price_bermudan_lsm <- function(sim_snap, ex_idx, jN, K, discount_curve, pay_dates, alphas) {
  snaps <- sim_snap$snapshots
  n_paths <- dim(snaps)[1]; n_forw <- dim(snaps)[2]; n_obs <- dim(snaps)[3]
  stopifnot(max(ex_idx) <= n_obs)
  # Precompute deterministic weights A0_weights = alpha_k * P0(T_{k+1})
  P0 <- vapply(pay_dates, discount_curve$interpolate, numeric(1))
  A0_w <- alphas * P0
  # helper for S_t at exercise index e
  S_from_snapshot <- function(e) {
    idx <- ex_idx[e]  # observation counter aligned with reset indices
    k0 <- ex_idx[e]
    # remaining indices k = k0..jN
    ks <- k0:jN
    # weights
    A0_rem <- sum(A0_w[ks])
    w <- A0_w[ks] / A0_rem
    # take forwards at obs idx snapshot for those ks
    L_mat <- snaps[, ks, idx, drop=FALSE]
    # weighted average per path
    sapply(1:n_paths, function(p) sum(w * L_mat[p, ]))
  }
  # A0_rem per exercise e (deterministic) for payoff to t, but we discount to 0 directly
  A0_rem_vec <- sapply(ex_idx, function(k0) sum(A0_w[k0:jN]))
  P0_ex <- vapply(pay_dates[ex_idx], discount_curve$interpolate, numeric(1)) # P(0, T_ex)
  # Cashflow PV to time 0, initialize to 0
  cf0 <- rep(0.0, n_paths)
  exercised <- rep(FALSE, n_paths)

  # Backward induction over exercise dates
  for (e in rev(seq_along(ex_idx))) {
    k0 <- ex_idx[e]
    # State: swap rate at time t_e
    S_t <- S_from_snapshot(e)
    ex_pv0 <- A0_rem_vec[e] * pmax(S_t - K, 0.0)

    # Continuation value at t_e: take current cf0 (PV to 0) and divide by P(0, T_e)
    cont_t <- ifelse(P0_ex[e] > 0, cf0 / P0_ex[e], 0.0)

    # Only regress on ITM paths to reduce noise
    itm <- which((S_t - K) > 0 & !exercised)
    if (length(itm) >= 3) {
      X <- cbind(1.0, S_t[itm], S_t[itm]^2)
      y <- cont_t[itm]
      # OLS
      beta <- try(solve(t(X) %*% X, t(X) %*% y), silent=TRUE)
      if (inherits(beta, "try-error")) {
        yhat <- rep(mean(y), length(S_t))
      } else {
        yhat <- as.numeric(cbind(1.0, S_t, S_t^2) %*% beta)
      }
    } else {
      yhat <- rep(mean(cont_t[!exercised]), length(S_t))
    }

    # Exercise decision (only for those not yet exercised)
    exercise_now <- (!exercised) & (ex_pv0 > P0_ex[e] * yhat)
    # Update cf0: if exercise now, set to ex_pv0; else keep previous cf0
    cf0[exercise_now] <- ex_pv0[exercise_now]
    exercised[exercise_now] <- TRUE
  }
  mean(cf0)
}
