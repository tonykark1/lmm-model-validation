#' Rebonato approximation and calibration of LMM instantaneous vols to ATM swaption vols
#'
#' @export
rebonato_swaption_var_inst <- function(i0, jN, F, deltas_float, ends, discount_curve, A_fixed, sigma, R) {
  # weights w_i for i in [i0..jN]
  idx <- i0:jN
  DF_i <- vapply(ends[idx], discount_curve$interpolate, numeric(1))
  w <- (deltas_float[idx] * DF_i) / A_fixed / (1 + deltas_float[idx] * F[idx])
  # instantaneous variance of swap rate
  s2 <- 0.0
  for (a in seq_along(idx)) {
    i <- idx[a]
    for (b in seq_along(idx)) {
      j <- idx[b]
      s2 <- s2 + w[a]*w[b] * F[i]*F[j] * R[i,j] * sigma[i]*sigma[j]
    }
  }
  s2
}

#' Compute Black ATM vol for swaption (i0..jN) via Rebonato (assuming time-constant)
#' @export
rebonato_swaption_atm_vol <- function(i0, jN, F, deltas_float, ends, discount_curve, A_fixed, sigma, R, tau_expiry) {
  s2 <- rebonato_swaption_var_inst(i0, jN, F, deltas_float, ends, discount_curve, A_fixed, sigma, R)
  # If instantaneous var is constant in [0, T0], Black vol ≈ sqrt(s2)
  sqrt(max(s2, 0))
}

#' Build swaption grid indices over 3M float schedule for (expiry, tenor) nodes
#' @export
build_swaption_grid_indices <- function(proj_forwards, valuation_date, expiries, tenors) {
  spot <- valuation_date
  ends <- as.Date(proj_forwards$end)
  res <- data.frame(expiry=character(), tenor=character(), i0=integer(), jN=integer(), expiry_date=as.Date(character()), end_date=as.Date(character()), stringsAsFactors = FALSE)
  for (e in expiries) for (t in tenors) {
    T0 <- add_tenor(spot, e)
    Tend <- add_tenor(T0, t)
    # i0 is first index with end > T0; jN is last with end <= Tend
    i0 <- which(ends > T0)[1]
    jN <- tail(which(ends <= Tend), 1)
    if (is.na(i0) || is.na(jN) || jN < i0) next
    res <- rbind(res, data.frame(expiry=e, tenor=t, i0=i0, jN=jN, expiry_date=T0, end_date=Tend))
  }
  res
}

#' Calibrate sigma vector to ATM vols on a grid using Rebonato
#' @export
calibrate_lmm_sigma_to_atm <- function(target_nodes, tenor_grid, discount_curve, R, init_sigma = NULL, lb=1e-4, ub=2.0, lambda_smooth=1e-4) {
  F <- tenor_grid$F0; deltas <- tenor_grid$deltas; ends <- tenor_grid$ends
  n <- length(F)
  if (is.null(init_sigma)) init_sigma <- rep(0.20, n)
  # precompute A_fixed for each node
  A_map <- vapply(seq_len(nrow(target_nodes)), function(k) {
    T0 <- target_nodes$expiry_date[k]; Tend <- target_nodes$end_date[k]
    sch <- swap_annuity_and_forward(discount_curve, tenor_grid$starts[1], T0, Tend, "30E/360", "1Y")
    sch$A
  }, numeric(1))
  # objective
  obj <- function(par) {
    sigma <- pmax(pmin(par, ub), lb)
    err2 <- 0.0
    # smoothness penalty on second differences
    d2 <- diff(sigma, differences = 2)
    pen <- lambda_smooth * sum(d2*d2)
    for (k in seq_len(nrow(target_nodes))) {
      i0 <- target_nodes$i0[k]; jN <- target_nodes$jN[k]
      tau <- day_count_fraction(discount_curve$meta$valuation_date, target_nodes$expiry_date[k], "ACT/365F")
      A_fixed <- A_map[k]
      vol_model <- rebonato_swaption_atm_vol(i0, jN, F, deltas, ends, discount_curve, A_fixed, sigma, R, tau)
      err <- vol_model - target_nodes$atm_vol[k]
      err2 <- err2 + err*err
    }
    err2 + pen
  }
  res <- optim(init_sigma, obj, method="L-BFGS-B", lower=rep(lb, n), upper=rep(ub, n))
  list(sigma=pmax(pmin(res$par, ub), lb), value=res$value, convergence=res$convergence)
}
