# Reverse log-Euler caplet PV through the package simulator's observer tape.
# Source R/*.R first. All F0 nodes move independently with P0_fix1 held fixed.
caplet_adjoint <- function(fx, i, K, n_paths=4000L, steps=2L, seed=17L) {
  F <- fx$F0
  N <- length(F)
  d <- fx$deltas
  stopifnot(all(F > 0), i %in% seq_len(N), length(i)==1, length(K)==1,
            fx$T_fix[1] > 0, n_paths >= 2, steps >= 1)
  rho <- build_correlation(fx$T_fix,fx$beta)
  R <- lmm_factor_loadings(rho,NULL)$rho
  R <- R*upper.tri(R)
  times <- numeric()
  tape <- list()
  record <- function(t,L) {
    times <<- c(times,t)
    tape[[length(times)]] <<- L
  }
  lmm_simulate(F,d,fx$T_fix,fx$T_pay,vol=fx$vol,rho=rho,
               scheme="euler",measure="terminal",n_paths=n_paths,
               steps_per_period=steps,seed=seed,observer=record,
               keep_snapshots=FALSE,horizon=fx$T_fix[i])
  L <- tape[[length(times)]]
  # At fixing the payment bond divided by the final bond is the product
  # of (1 + delta_j L_j) strictly after the caplet index.
  weight <- rep(fx$P0_fix1/prod(1+d*F)*d[i],n_paths)
  later <- which(seq_len(N)>i)
  for (j in later) weight <- weight*(1+d[j]*L[,j])
  pv <- weight*pmax(L[,i]-K,0)
  adj <- matrix(0,n_paths,N)
  adj[,i] <- weight*(L[,i]>K)*L[,i]
  for (j in later) adj[,j] <- pv*d[j]*L[,j]/(1+d[j]*L[,j])
  for (s in rev(seq_len(length(times)-1L))) {
    dt <- times[s+1]-times[s]
    sig <- .lmm_vol_at(fx$vol,times[s]+dt/2,N)*(fx$T_fix>times[s]+1e-12)
    G <- sweep(tape[[s]],2,d,"*")
    # d[g_j]/d[log L_j] = delta_j L_j / (1 + delta_j L_j)^2
    adj <- adj - dt*(adj %*% (R*outer(sig,sig))) * G/(1+G)^2
  }
  # Convert log-state sensitivities and differentiate the initial terminal bond.
  delta <- sweep(adj,2,F,"/") - outer(pv,d/(1+d*F))
  list(price=mean(pv),delta=colMeans(delta),se=apply(delta,2,sd)/sqrt(n_paths))
}
