#' Libor Market Model (LMM) core: correlation, simulation, MC pricers
#'
#' Implements:
#'  - build_correlation: exponential-decay correlation on tenor grid
#'  - lmm_simulate: Euler log scheme with frozen-drifts approximation under spot measure
#'  - price_caplet_mc, price_swaption_mc (European) using simulated paths
#'
#' Inputs are based on a projection curve to get initial forwards and accruals.
#'
#' @export
build_correlation <- function(times, beta=0.1) {
  n <- length(times)
  R <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) R[i,j] <- exp(-beta * abs(times[i] - times[j]))
  R
}

#' Cholesky (with jitter if needed)
chol_psd <- function(R) {
  eps <- 1e-12
  for (k in 1:5) {
    ok <- TRUE
    out <- try(chol(R + diag(eps, nrow(R))), silent=TRUE)
    if (!inherits(out, "try-error")) return(out)
    eps <- eps * 10
  }
  stop("Cholesky failed; correlation not SPD")
}

#' Build tenor grid from a projection curve's forward table
#' Expect columns: start, end, alpha, F
#' @export
tenor_from_projection <- function(proj_forwards, valuation_date, dcc="ACT/365F") {
  starts <- as.Date(proj_forwards$start); ends <- as.Date(proj_forwards$end)
  n <- length(ends)
  # time to reset (T_i) in years from valuation_date
  T <- sapply(ends, function(d) day_count_fraction(valuation_date, d, dcc))
  deltas <- as.numeric(sapply(1:n, function(i) day_count_fraction(starts[i], ends[i], "ACT/360")))
  F0 <- as.numeric(proj_forwards$F)
  list(T=T, deltas=deltas, F0=F0, starts=starts, ends=ends)
}

#' LMM simulation
#' @param F0 initial forwards (length n)
#' @param deltas accrual year fractions for each forward (length n)
#' @param T reset times for each forward (years) (length n)
#' @param vol vector of instantaneous vols per forward (constant in time) length n
#' @param beta correlation-decay parameter (builds correlation on reset times)
#' @param n_paths number of Monte Carlo paths
#' @param n_steps_per_period time steps per accrual period
#' @return list with paths: array [n_paths, n] of forward rates at their reset times
#' @export
lmm_simulate <- function(F0, deltas, T, vol, beta=0.1, n_paths=2000L, n_steps_per_period=8L) {
  n <- length(F0)
  # time grid from t=0 to max(T)
  Tmax <- max(T)
  # number of steps: sum over periods * n_steps_per_period approximated
  dt_global <- min(diff(sort(unique(c(0, T))))) / n_steps_per_period
  n_steps <- max(1L, as.integer(ceiling(Tmax / dt_global)))
  times <- seq(0, by=dt_global, length.out=n_steps+1)
  # correlation and Cholesky
  R <- build_correlation(T, beta=beta)
  C <- chol_psd(R)
  # allocate
  F <- matrix(rep(F0, each=n_paths), nrow=n_paths)  # current forward vector per path
  out <- matrix(NA_real_, nrow=n_paths, ncol=n)     # store L_i at its reset time
  cur_time <- 0.0
  for (k in 2:length(times)) {
    t_prev <- times[k-1]; t_cur <- times[k]; dt <- t_cur - t_prev
    # determine which forwards are still alive (reset in future)
    alive <- which(T > t_prev + 1e-12)
    if (length(alive) == 0) break
    m <- length(alive)
    # drifts (frozen drift approx)
    mu <- rep(0.0, n_paths * m)
    dim(mu) <- c(n_paths, m)
    # compute drift coefficients per path using current F (vectorized)
    # mu_i = sum_{j>=i} rho_ij * sigma_i * sigma_j * delta_j * L_j / (1 + delta_j L_j)
    sigma <- vol[alive]
    for (ii in 1:m) {
      i_idx <- alive[ii]
      # contributions from j >= i
      j_idx <- alive[alive >= i_idx]
      # map to local positions
      j_loc <- match(j_idx, alive)
      # correlation slice
      rho_i <- R[i_idx, j_idx]
      # pull L_j for all paths
      Lj <- F[, j_idx, drop=FALSE]
      denom <- 1 + t(matrix(deltas[j_idx], nrow=1, ncol=length(j_idx))) * Lj
      # sum over j
      # for efficiency, do a weighted sum path-wise
      contrib <- 0.0
      for (kk in 1:length(j_idx)) {
        contrib <- contrib + rho_i[kk] * sigma[ii] * vol[j_idx[kk]] * deltas[j_idx[kk]] * (Lj[, kk] / denom[, kk])
      }
      mu[, ii] <- contrib
    }
    # Generate correlated normals for m factors
    Z <- matrix(rnorm(n_paths * m), nrow=n_paths) %*% t(C[alive, alive, drop=FALSE])
    # Euler log step for alive forwards
    for (ii in 1:m) {
      idx <- alive[ii]
      # vectorized update
      F[, idx] <- F[, idx] * exp( (mu[, ii] - 0.5 * vol[idx]^2) * dt + vol[idx] * sqrt(dt) * Z[, ii] )
    }
    # If some forwards just reset at t_cur, record
    just_reset <- which(abs(T - t_cur) < 1e-10)
    if (length(just_reset) > 0) {
      out[, just_reset] <- F[, just_reset, drop=FALSE]
    }
    cur_time <- t_cur
  }
  list(paths_at_reset=out, F0=F0, deltas=deltas, T=T)
}

#' Price a caplet on forward i (pay at T_{i+1}): delta_i * max(L_i(T_i) - K, 0) discounted with OIS
#' @export
price_caplet_mc <- function(sim, i, K, discount_curve, pay_date) {
  L_Ti <- sim$paths_at_reset[, i]
  payoff <- sim$deltas[i] * pmax(L_Ti - K, 0.0)
  DF0 <- discount_curve$interpolate(pay_date)
  DF0 * mean(payoff)
}

#' European payer swaption MC (exercise at expiry index i0 on swap [i0..jN])
#' @export
price_swaption_mc <- function(sim, i0, jN, K, discount_curve, pay_dates, alphas) {
  L_slice <- sim$paths_at_reset[, i0:jN, drop=FALSE]
  # compute swap rate at expiry using simulated forwards
  # S = (sum_{k=i0..jN} alpha_k P(0,t_{k+1}) L_k(T_{k})) / A , with A = sum alpha_k P(0, t_{k+1})
  DF <- sapply(pay_dates[i0:jN], discount_curve$interpolate)
  A <- sum(alphas[i0:jN] * DF)
  numer <- rowSums(t(alphas[i0:jN] * DF) * L_slice)
  S_T0 <- numer / A
  payoff <- A * pmax(S_T0 - K, 0.0)
  mean(payoff)
}


#' LMM simulation that records full forward vector at each reset time T_i
#' @export
lmm_simulate_snapshots <- function(F0, deltas, T, vol, beta=0.1, n_paths=2000L, n_steps_per_period=8L) {
  n <- length(F0)
  Tmax <- max(T)
  dt_global <- min(diff(sort(unique(c(0, T))))) / n_steps_per_period
  n_steps <- max(1L, as.integer(ceiling(Tmax / dt_global)))
  times <- seq(0, by=dt_global, length.out=n_steps+1)
  R <- build_correlation(T, beta=beta)
  C <- chol_psd(R)
  F <- matrix(rep(F0, each=n_paths), nrow=n_paths)
  # snapshots: array [n_paths, n_forwards, n_resets]
  snaps <- array(NA_real_, dim=c(n_paths, n, n))
  next_reset_idx <- 1L
  for (k in 2:length(times)) {
    t_prev <- times[k-1]; t_cur <- times[k]; dt <- t_cur - t_prev
    alive <- which(T > t_prev + 1e-12)
    if (length(alive) == 0) break
    m <- length(alive)
    # drift
    sigma <- vol[alive]
    # compute mu for each alive index (frozen drift)
    mu <- matrix(0.0, nrow=n_paths, ncol=m)
    for (ii in 1:m) {
      i_idx <- alive[ii]
      j_idx <- alive[alive >= i_idx]
      Lj <- F[, j_idx, drop=FALSE]
      denom <- 1 + t(matrix(deltas[j_idx], nrow=1, ncol=length(j_idx))) * Lj
      contrib <- 0.0
      for (kk in 1:length(j_idx)) {
        contrib <- contrib + R[i_idx, j_idx[kk]] * vol[i_idx] * vol[j_idx[kk]] * deltas[j_idx[kk]] * (Lj[, kk] / denom[, kk])
      }
      mu[, ii] <- contrib
    }
    # correlated shocks
    Z_unc <- matrix(rnorm(n_paths * m), nrow=n_paths)
    Z <- Z_unc %*% t(C[alive, alive, drop=FALSE])
    # update
    for (ii in 1:m) {
      idx <- alive[ii]
      F[, idx] <- F[, idx] * exp( (mu[, ii] - 0.5 * vol[idx]^2) * dt + vol[idx] * sqrt(dt) * Z[, ii] )
    }
    # record snapshot exactly at reset times
    just_reset <- which(abs(T - t_cur) < 1e-10)
    if (length(just_reset) > 0) {
      for (jj in just_reset) {
        snaps[, jj, next_reset_idx] <- F[, jj]
      }
      # also store entire vector at this time for all forwards
      snaps[, , next_reset_idx] <- F
      next_reset_idx <- next_reset_idx + 1L
    }
  }
  list(snapshots=snaps, F0=F0, deltas=deltas, T=T)
}
