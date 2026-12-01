#' Rebonato abcd instantaneous volatility
#'
#' sigma(tau) = (a + b tau) exp(-c tau) + d, with tau = time to fixing.
#' Forward i has sigma_i(t) = k_i * sigma(T_fix[i] - t) for t < T_fix[i].
#' Admissible parameters: c > 0, d > 0, a + d > 0.
#' @param tau time to fixing (years)
#' @param a,b,c,d abcd parameters
#' @export
abcd_vol <- function(tau, a, b, c, d) (a + b * tau) * exp(-c * tau) + d

#' Integrated covariance of two abcd forwards
#'
#' int_(t0)^(t1) sigma(T_i - t) sigma(T_j - t) dt (without the k factors or
#' correlation). Closed-form by numerical quadrature.
#' @param p numeric c(a, b, c, d)
#' @param T_i,T_j fixing times of the two forwards
#' @param t0,t1 integration interval
#' @export
abcd_cov_integral <- function(T_i, T_j, t1, p, t0 = 0) {
  if (t1 <= t0) return(0)
  f <- function(t) abcd_vol(T_i - t, p[1], p[2], p[3], p[4]) * abcd_vol(T_j - t, p[1], p[2], p[3], p[4])
  stats::integrate(f, t0, t1, rel.tol = 1e-10, subdivisions = 200L)$value
}

#' Black caplet vol implied by abcd for a forward fixing at T
#' @param T fixing time(s) in years
#' @param p numeric c(a, b, c, d)
#' @export
abcd_caplet_vol <- function(T, p) {
  vapply(T, function(Ti) if (Ti <= 0) NA_real_ else sqrt(abcd_cov_integral(Ti, Ti, Ti, p) / Ti), numeric(1))
}

#' Vol function for lmm_simulate() from abcd parameters and k_i
#' @param p numeric c(a, b, c, d)
#' @param T_fix fixing times of the forwards
#' @param k per-forward scaling factors
#' @return function(t) giving the vector of instantaneous vols at time t
#' @export
lmm_abcd_vol_fun <- function(p, T_fix, k = rep(1, length(T_fix))) {
  force(p); force(T_fix); force(k)
  function(t) {
    tau <- T_fix - t
    ifelse(tau > 0, k * abcd_vol(tau, p[1], p[2], p[3], p[4]), 0)
  }
}

#' Calibrate abcd (and optional k_i) to caplet vols
#'
#' Step 1 fits (a, b, c, d) by least squares on the caplet vols. Step 2 sets
#' k_i = market vol / abcd vol, so the caplet fit becomes exact; how far the
#' k_i are from 1 measures how well a single abcd shape explains the market.
#'
#' @param T_fix fixing times of the caplets
#' @param vols market Black caplet vols
#' @param start initial c(a, b, c, d)
#' @return list(par, k, fit_vols, rmse_bp (abcd only, in vol bp), convergence)
#' @export
calibrate_abcd <- function(T_fix, vols, start = c(0.05, 0.5, 1, 0.15)) {
  ok <- T_fix > 0 & is.finite(vols)
  Tm <- T_fix[ok]; vm <- vols[ok]
  obj <- function(p) {
    if (p[1] + p[4] <= 0) return(1e6)
    sum((abcd_caplet_vol(Tm, p) - vm)^2)
  }
  fit_once <- function(p0) stats::optim(p0, obj, method = "L-BFGS-B",
                                         lower = c(-0.5, -2, 0.01, 1e-4), upper = c(2, 5, 10, 2),
                                         control = list(factr = 1e5, maxit = 1000))
  # the objective uses quadrature, so a line search can stall (code 52) on
  # numerical noise near the optimum; restart from where it stopped
  res <- fit_once(start)
  for (r in 1:3) if (res$convergence != 0) res <- fit_once(res$par)
  fit <- rep(NA_real_, length(T_fix))
  fit[ok] <- abcd_caplet_vol(Tm, res$par)
  k <- vols / fit
  list(par = stats::setNames(res$par, c("a", "b", "c", "d")), k = k, fit_vols = fit,
       rmse_bp = sqrt(mean((fit[ok] - vm)^2)) * 1e4, convergence = res$convergence)
}
