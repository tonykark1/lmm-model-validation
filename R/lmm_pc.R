#' LMM with PCA factor reduction and predictor–corrector drift
#'
#' - PCA on the correlation matrix R to k factors
#' - Predictor–corrector: compute drift with current F (predict), then correct using mid F
#' @export
lmm_simulate_pc <- function(F0, deltas, T, vol, beta=0.1, n_paths=2000L, n_steps_per_period=8L, k_factors=3L) {
  n <- length(F0)
  Tmax <- max(T)
  dt_global <- min(diff(sort(unique(c(0, T))))) / max(1L, n_steps_per_period)
  n_steps <- max(1L, as.integer(ceiling(Tmax / dt_global)))
  times <- seq(0, by=dt_global, length.out=n_steps+1)
  # Correlation and PCA
  R <- build_correlation(T, beta=beta)
  ev <- eigen(R, symmetric=TRUE)
  k <- min(k_factors, n)
  L <- ev$vectors[, 1:k, drop=FALSE] %*% diag(sqrt(pmax(ev$values[1:k], 0)), k)
  # Allocate
  F <- matrix(rep(F0, each=n_paths), nrow=n_paths)
  out <- matrix(NA_real_, nrow=n_paths, ncol=n)
  for (kstep in 2:length(times)) {
    t_prev <- times[kstep-1]; t_cur <- times[kstep]; dt <- t_cur - t_prev
    alive <- which(T > t_prev + 1e-12)
    if (length(alive) == 0) break
    m <- length(alive)
    sig <- vol[alive]
    # generate k-factor normals and project
    Zk <- matrix(rnorm(n_paths * k), nrow=n_paths)
    Z <- Zk %*% t(L[alive, , drop=FALSE])
    # Predictor drift using frozen drift
    mu_pred <- matrix(0.0, nrow=n_paths, ncol=m)
    for (ii in 1:m) {
      i_idx <- alive[ii]
      j_idx <- alive[alive >= i_idx]
      Lj <- F[, j_idx, drop=FALSE]
      denom <- 1 + t(matrix(deltas[j_idx], nrow=1, ncol=length(j_idx))) * Lj
      accum <- 0.0
      for (kk in 1:length(j_idx)) {
        accum <- accum + R[i_idx, j_idx[kk]] * vol[i_idx] * vol[j_idx[kk]] * deltas[j_idx[kk]] * (Lj[, kk] / denom[, kk])
      }
      mu_pred[, ii] <- accum
    }
    # Predict F*
    F_pred <- F
    for (ii in 1:m) {
      idx <- alive[ii]
      F_pred[, idx] <- F[, idx] * exp( (mu_pred[, ii] - 0.5 * vol[idx]^2) * dt + vol[idx] * sqrt(dt) * Z[, ii] )
    }
    # Corrector: recompute drift at mid using average of F and F_pred
    F_mid <- 0.5 * (F + F_pred)
    mu_corr <- matrix(0.0, nrow=n_paths, ncol=m)
    for (ii in 1:m) {
      i_idx <- alive[ii]
      j_idx <- alive[alive >= i_idx]
      Lj <- F_mid[, j_idx, drop=FALSE]
      denom <- 1 + t(matrix(deltas[j_idx], nrow=1, ncol=length(j_idx))) * Lj
      accum <- 0.0
      for (kk in 1:length(j_idx)) {
        accum <- accum + R[i_idx, j_idx[kk]] * vol[i_idx] * vol[j_idx[kk]] * deltas[j_idx[kk]] * (Lj[, kk] / denom[, kk])
      }
      mu_corr[, ii] <- accum
    }
    # Final update using corrected drift
    for (ii in 1:m) {
      idx <- alive[ii]
      F[, idx] <- F[, idx] * exp( (mu_corr[, ii] - 0.5 * vol[idx]^2) * dt + vol[idx] * sqrt(dt) * Z[, ii] )
    }
    # Record at reset
    just_reset <- which(abs(T - t_cur) < 1e-10)
    if (length(just_reset) > 0) {
      out[, just_reset] <- F[, just_reset, drop=FALSE]
    }
  }
  list(paths_at_reset=out, F0=F0, deltas=deltas, T=T)
}
