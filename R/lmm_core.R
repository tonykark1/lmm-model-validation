#' LIBOR / forward market model (LMM): tenor structure, factors, simulation
#'
#' Tenor structure: forward i (i = 1..N) accrues over [T_fix[i], T_pay[i]]
#' with accrual delta[i], fixes at T_fix[i] and pays at T_pay[i]. Periods
#' are contiguous: T_pay[i] = T_fix[i + 1]. Times are in years from the
#' valuation date.
#'
#' Dynamics (lognormal): dL_i / L_i = mu_i dt + sigma_i(t) dW_i, with
#' d<W_i, W_j> = rho_ij dt. With g_j = delta_j L_j / (1 + delta_j L_j):
#'   terminal measure (numeraire P(t, T_N)):
#'     mu_i = - sigma_i * sum_(j > i)            rho_ij sigma_j g_j
#'   spot measure (discretely rolled bank account):
#'     mu_i = + sigma_i * sum_(j alive, j <= i)  rho_ij sigma_j g_j
#'
#' Discounting is single-curve: zero-coupon bonds are implied by the
#' simulated forwards, and `P0_fix1` is the deterministic discount factor
#' from time 0 to the first fixing.
#' @name lmm
NULL

#' Exponential-decay correlation rho_ij = exp(-beta |t_i - t_j|)
#' @param times fixing times of the forwards
#' @param beta decay parameter (>= 0)
#' @export
build_correlation <- function(times, beta = 0.1) {
  exp(-beta * abs(outer(times, times, "-")))
}

#' Factor loadings for a correlation matrix
#'
#' Eigen-decomposition, truncated to `n_factors`, with rows rescaled to unit
#' length so the reduced correlation still has a unit diagonal (Rebonato).
#' @param rho correlation matrix
#' @param n_factors number of factors kept (NULL = full rank)
#' @return list(B = N x k loadings, rho = B B')
#' @export
lmm_factor_loadings <- function(rho, n_factors = NULL) {
  ev <- eigen((rho + t(rho)) / 2, symmetric = TRUE)
  k <- if (is.null(n_factors)) nrow(rho) else min(as.integer(n_factors), nrow(rho))
  B <- ev$vectors[, seq_len(k), drop = FALSE] %*% diag(sqrt(pmax(ev$values[seq_len(k)], 0)), k)
  B <- B / sqrt(rowSums(B^2))
  list(B = B, rho = B %*% t(B))
}

#' Cholesky with jitter (kept for callers that need it)
#' @param R symmetric positive semi-definite matrix
#' @export
chol_psd <- function(R) {
  eps <- 1e-12
  for (k in 1:6) {
    out <- try(chol(R + diag(eps, nrow(R))), silent = TRUE)
    if (!inherits(out, "try-error")) return(out)
    eps <- eps * 10
  }
  stop("Cholesky failed; correlation not positive semi-definite")
}

#' Tenor structure from a projection curve's forward table
#'
#' @param proj_forwards data.frame with start, end, F (from projection_curve_bootstrap)
#' @param valuation_date Date
#' @param dcc day count for the time axis
#' @param accrual_dcc day count for accruals
#' @return list(T_fix, T_pay, deltas, F0, starts, ends, T = T_fix)
#' @export
tenor_from_projection <- function(proj_forwards, valuation_date, dcc = "ACT/365F", accrual_dcc = "ACT/360") {
  starts <- as.Date(proj_forwards$start); ends <- as.Date(proj_forwards$end)
  yf <- function(d) vapply(d, function(x) day_count_fraction(valuation_date, x, dcc), numeric(1))
  deltas <- vapply(seq_along(starts), function(i) day_count_fraction(starts[i], ends[i], accrual_dcc), numeric(1))
  T_fix <- yf(starts)
  list(T_fix = T_fix, T_pay = yf(ends), deltas = deltas, F0 = as.numeric(proj_forwards$F),
       starts = starts, ends = ends, T = T_fix)
}

# instantaneous vols for all forwards at time t
.lmm_vol_at <- function(vol, t, N) {
  v <- if (is.function(vol)) vol(t) else vol
  if (length(v) != N) stop("vol must have one entry per forward")
  as.numeric(v)
}

#' Simulate the LMM
#'
#' @param F0 initial forwards
#' @param deltas accrual fractions
#' @param T_fix fixing times (years)
#' @param T_pay payment times (years); T_pay[i] must equal T_fix[i + 1]
#' @param vol numeric vector (constant vol per forward) or function(t) returning
#'   the vector of instantaneous vols at time t
#' @param rho correlation matrix; if NULL, built from `beta` on T_fix
#' @param n_factors number of factors (NULL = full rank)
#' @param n_paths number of paths (even if antithetic)
#' @param steps_per_period time steps between consecutive fixing dates
#' @param measure "terminal" or "spot"
#' @param scheme "pc" (predictor-corrector drift), "euler", or "gz"
#'   (Glasserman-Zhao 2000: simulates the martingales V_k = D_(k-1) - D_k of
#'   deflated bonds with an exponential-martingale step, so deflated bonds are
#'   exact martingales on the grid at any step size; terminal measure only)
#' @param antithetic use antithetic normals
#' @param P0_fix1 discount factor from 0 to the first fixing
#' @param keep_snapshots keep the full forward vector at every fixing date
#'   (needed for swaptions, Bermudans and martingale tests)
#' @param seed optional RNG seed
#' @param beta correlation decay, used when rho is NULL
#' @param observer optional function(t, L) called at t = 0 and after every
#'   time step with the current forward matrix (paths x N); used by
#'   path-dependent studies such as the hedge backtest
#' @param horizon stop the simulation at this time; when it is finite the
#'   function returns NULL (only the observer's side effects matter)
#' @param rate "term" (LIBOR-style: forward i is fixed at T_fix[i]) or "rfr"
#'   (forward market model of Lyashenko & Mercurio 2019 for a backward-looking
#'   compounded rate such as ESTR or SOFR: forward i keeps moving through its
#'   accrual period, with vol scaled by g_i(t) = min(1, (T_pay_i - t) / delta_i),
#'   and is known only at T_pay[i]). "rfr" needs the terminal measure.
#' @param shift displacement s >= 0 (scalar or one per forward): L_i + s_i is
#'   lognormal, so forwards can go down to -s_i (displaced-diffusion LMM).
#'   Not available with scheme "gz".
#' @param regime independent variance switching, c(amplitude, intensity).
#'   Variance multiplier starts at 1 +/- amplitude with equal probability.
#'   The sign flips at the specified annual Poisson intensity. Held fixed
#'   within each step. Zero amplitude disables switching.
#' @return list with fixings (paths x N, L_i(T_fix_i)), settled (rate = "rfr":
#'   R_i(T_pay_i), the compounded rate known at payment), numeraire (paths x N,
#'   numeraire at each T_fix), numeraire_end (at T_pay[N]), N0, snapshots,
#'   P0_pay (model bond prices at T_pay), and the inputs
#' @export
lmm_simulate <- function(F0, deltas, T_fix, T_pay = c(T_fix[-1], NA), vol, rho = NULL, beta = 0.1,
                         n_factors = NULL, n_paths = 10000L, steps_per_period = 4L,
                         measure = c("terminal", "spot"), scheme = c("pc", "euler", "gz"),
                         antithetic = FALSE, P0_fix1 = 1, keep_snapshots = TRUE, seed = NULL,
                         observer = NULL, horizon = Inf, rate = c("term", "rfr"), shift = 0,
                         regime = c(0, 0)) {
  measure <- match.arg(measure); scheme <- match.arg(scheme); rate <- match.arg(rate)
  stopifnot(is.numeric(regime), length(regime) == 2L, all(is.finite(regime)),
            all(regime >= 0), regime[1] < 1)
  switching <- regime[1] > 0
  if (switching && scheme == "gz") stop("regime switching requires pc or euler")
  if (scheme == "gz" && measure != "terminal") stop("the Glasserman-Zhao scheme is implemented for the terminal measure")
  if (rate == "rfr" && measure != "terminal") stop("the RFR forward market model is implemented for the terminal measure")
  N <- length(F0)
  shift <- rep_len(as.numeric(shift), N)
  if (any(shift < 0)) stop("shift must be non-negative")
  if (any(shift > 0) && scheme == "gz") stop("the Glasserman-Zhao scheme is implemented without shift")
  if (any(F0 + shift <= 0)) stop("every F0 must be above -shift")
  stopifnot(length(deltas) == N, length(T_fix) == N)
  if (is.na(T_pay[N])) T_pay[N] <- T_fix[N] + deltas[N]
  if (any(diff(T_fix) <= 0)) stop("T_fix must be strictly increasing")
  if (N > 1 && max(abs(T_pay[-N] - T_fix[-1])) > 1e-8) stop("periods must be contiguous: T_pay[i] == T_fix[i+1]")
  if (!is.null(seed)) set.seed(seed)
  n_paths <- as.integer(n_paths)
  if (antithetic && n_paths %% 2L) n_paths <- n_paths + 1L

  if (is.null(rho)) rho <- build_correlation(T_fix, beta)
  fl <- lmm_factor_loadings(rho, n_factors)
  B <- fl$B; rho_eff <- fl$rho; k <- ncol(B)
  # drift masks: U[j, i] = rho_ij for the j that enter mu_i
  U <- if (measure == "terminal") rho_eff * upper.tri(rho_eff) else rho_eff * lower.tri(rho_eff, diag = TRUE)
  U <- t(U)  # now U[j, i]: row j contributes to column i
  sgn <- if (measure == "terminal") -1 else 1

  # time grid: every fixing date is a grid point
  knots <- sort(unique(c(0, T_fix[T_fix > 0], if (rate == "rfr") T_pay[N])))
  grid <- 0
  for (m in seq_len(length(knots) - 1L)) {
    grid <- c(grid, seq(knots[m], knots[m + 1L], length.out = steps_per_period + 1L)[-1])
  }

  L <- matrix(rep(F0, each = n_paths), nrow = n_paths)
  fixings <- matrix(NA_real_, n_paths, N)
  settled <- if (rate == "rfr") matrix(NA_real_, n_paths, N) else NULL
  smat <- matrix(shift, n_paths, N, byrow = TRUE)
  snaps <- if (keep_snapshots) vector("list", N) else NULL
  dmat <- matrix(deltas, n_paths, N, byrow = TRUE)

  drift <- function(Lm, sig, alive) {
    G <- dmat * (Lm + smat) / (1 + dmat * Lm)
    H <- sweep(G, 2, sig * alive, `*`)       # dead forwards contribute nothing
    sgn * sweep(H %*% U, 2, sig, `*`)
  }

  record <- function(i_fix) {
    for (i in i_fix) {
      fixings[, i] <<- L[, i]
      if (keep_snapshots) snaps[[i]] <<- L
    }
  }
  if (switching) {
    # Each antithetic pair shares one independent regime history.
    uniforms <- function() if (antithetic) rep(stats::runif(n_paths / 2), 2) else stats::runif(n_paths)
    state <- ifelse(uniforms() < 0.5, -1, 1)
  }
  record(which(T_fix <= 0))
  if (!is.null(observer)) observer(0, L)

  for (s in seq_len(length(grid) - 1L)) {
    t0 <- grid[s]; t1 <- grid[s + 1L]; dt <- t1 - t0
    tm <- 0.5 * (t0 + t1)
    alive <- as.numeric((if (rate == "rfr") T_pay else T_fix) > t0 + 1e-12)
    if (!any(alive > 0)) break
    sig <- .lmm_vol_at(vol, tm, N) * alive
    if (rate == "rfr") sig <- sig * .rfr_decay(T_fix, T_pay, t0, t1)
    Z <- if (antithetic) {
      h <- matrix(stats::rnorm(n_paths / 2 * k), ncol = k); rbind(h, -h)
    } else matrix(stats::rnorm(n_paths * k), ncol = k)
    BZ <- Z %*% t(B)                                  # unit-variance correlated shocks
    if (scheme == "gz") {
      L <- .gz_step(L, BZ, sig, alive, dmat, U, dt)
    } else {
      diff_term <- sweep(sqrt(dt) * BZ, 2, sig, `*`) - matrix(0.5 * sig^2 * dt, n_paths, N, byrow = TRUE)
      mu0 <- drift(L, sig, alive)
      if (switching) {
        v <- 1 + regime[1] * state
        diff_term <- sweep(sqrt(v * dt) * BZ, 2, sig, `*`) - outer(v, 0.5 * sig^2 * dt)
        mu0 <- mu0 * v
        flip <- uniforms() < -0.5 * expm1(-2 * regime[2] * dt)
        state[flip] <- -state[flip]
      }
      if (scheme == "pc") {
        L_pred <- (L + smat) * exp(mu0 * dt + diff_term) - smat
        mu1 <- drift(L_pred, sig, alive)
        if (switching) mu1 <- mu1 * v
        mu <- 0.5 * (mu0 + mu1)
      } else mu <- mu0
      upd <- exp(mu * dt + diff_term)
      upd[, alive == 0] <- 1
      L <- (L + smat) * upd - smat
    }
    record(which(abs(T_fix - t1) < 1e-10))
    if (rate == "rfr") for (i in which(abs(T_pay - t1) < 1e-10)) settled[, i] <- L[, i]
    if (!is.null(observer)) observer(t1, L)
    if (t1 >= horizon - 1e-10) break
  }
  if (is.finite(horizon)) return(NULL)

  # numeraire at each fixing date
  numeraire <- matrix(NA_real_, n_paths, N)
  if (measure == "terminal") {
    for (i in seq_len(N)) {
      Li <- if (keep_snapshots) snaps[[i]] else NULL
      if (is.null(Li)) stop("terminal measure needs keep_snapshots = TRUE for the numeraire")
      idx <- i:N
      numeraire[, i] <- 1 / apply(1 + sweep(Li[, idx, drop = FALSE], 2, deltas[idx], `*`), 1, prod)
    }
    numeraire_end <- rep(1, n_paths)
    N0 <- P0_fix1 / prod(1 + deltas * F0)
  } else {
    numeraire[, 1] <- 1 / P0_fix1
    if (N > 1) for (i in 2:N) numeraire[, i] <- numeraire[, i - 1L] * (1 + deltas[i - 1L] * fixings[, i - 1L])
    numeraire_end <- numeraire[, N] * (1 + deltas[N] * fixings[, N])
    N0 <- 1
  }

  list(fixings = fixings, settled = settled, rate = rate, shift = shift, numeraire = numeraire, numeraire_end = numeraire_end, N0 = N0,
       snapshots = snaps, P0_pay = P0_fix1 / cumprod(1 + deltas * F0), P0_fix1 = P0_fix1,
       F0 = F0, deltas = deltas, T_fix = T_fix, T_pay = T_pay, rho = rho_eff,
       measure = measure, scheme = scheme, n_paths = n_paths, antithetic = antithetic,
       regime = regime)
}

# RMS of the RFR vol decay g_i(t) = min(1, (T_pay_i - t) / delta_i)^+ over a
# step [t0, t1], so the step variance sigma^2 g^2 dt is exact for constant sigma
.rfr_decay <- function(T_fix, T_pay, t0, t1) {
  d <- T_pay - T_fix
  G2 <- function(t) {                    # integral of g^2 from 0 to t
    pre <- pmin(t, T_fix)
    a <- pmax(pmin(t, T_pay) - T_fix, 0)
    pre + (d^3 - (d - a)^3) / (3 * d^2)
  }
  sqrt(pmax(G2(t1) - G2(t0), 0) / (t1 - t0))
}

#' Black vol of a compounded RFR caplet in the forward market model
#'
#' For constant instantaneous vol sigma and linear decay over the accrual
#' period [T_start, T_end], the Black variance to T_end is
#' sigma^2 (T_start + (T_end - T_start) / 3). The returned vol is that
#' variance spread over T_end, so an RFR caplet always has a lower effective
#' vol than a term-rate caplet on the same forward.
#' @param sigma instantaneous vol of the forward
#' @param T_start,T_end start and end of the accrual period (T_start >= 0)
#' @export
rfr_caplet_vol <- function(sigma, T_start, T_end) {
  stopifnot(all(T_start >= 0), all(T_end > T_start))
  sigma * sqrt((T_start + (T_end - T_start) / 3) / T_end)
}

# One Glasserman-Zhao step under the terminal measure.
# D_k = P(t, T_pay_k) / P(t, T_pay_N) are martingales; V_k = D_(k-1) - D_k
# = delta_k L_k D_k is stepped as V * exp(-|nu|^2 dt / 2 + sqrt(dt) nu.Z), with
# nu_k = sigma_k b_k + sum_(j>k) G_j b_j, G_j = delta_j L_j sigma_j / (1 + delta_j L_j).
# |nu_k|^2 = sigma_k^2 + 2 sigma_k c_k + Q_k, c = G U (U[j, i] = rho_ij for j > i),
# Q_k = Q_(k+1) + G_(k+1)^2 + 2 G_(k+1) c_(k+1). Then L_k = V_k / (delta_k D_k).
.gz_step <- function(L, BZ, sig, alive, dmat, U, dt) {
  N <- ncol(L); al <- which(alive > 0)
  if (!length(al)) return(L)
  M <- outer(seq_len(N), seq_len(N), ">") * 1                  # M[j, k] = 1 if j > k: X %*% M = suffix sums
  G <- sweep(dmat * L / (1 + dmat * L), 2, sig, `*`)          # zero for dead forwards (sig = 0)
  cc <- G %*% U
  Q <- matrix(0, nrow(L), N)
  if (N > 1) for (k in (N - 1L):1L) Q[, k] <- Q[, k + 1L] + G[, k + 1L]^2 + 2 * G[, k + 1L] * cc[, k + 1L]
  nu2 <- sweep(2 * cc, 2, sig, `*`) + Q + matrix(sig^2, nrow(L), N, byrow = TRUE)
  nuZ <- sweep(BZ, 2, sig, `*`) + (G * BZ) %*% M
  # current V from L (only alive forwards matter; later forwards are all alive)
  V <- dmat * L * exp(log1p(dmat * L) %*% M)                  # D_k = prod_(j>k) (1 + delta_j L_j)
  V[, al] <- V[, al] * exp(-0.5 * nu2[, al, drop = FALSE] * dt + sqrt(dt) * nuZ[, al, drop = FALSE])
  Dnew <- 1 + V %*% M                                          # D_k = 1 + sum_(j>k) V_j
  L[, al] <- V[, al, drop = FALSE] / (dmat[, al, drop = FALSE] * Dnew[, al, drop = FALSE])
  L
}

# mean and standard error of deflated payoffs, scaled by N0
.lmm_mc_estimate <- function(sim, deflated) {
  n <- length(deflated)
  if (isTRUE(sim$antithetic)) {
    pairs <- 0.5 * (deflated[seq_len(n / 2)] + deflated[n / 2 + seq_len(n / 2)])
    se <- stats::sd(pairs) / sqrt(length(pairs))
  } else se <- stats::sd(deflated) / sqrt(n)
  list(price = sim$N0 * mean(deflated), se = sim$N0 * se)
}

#' Caplet on forward i by Monte Carlo
#'
#' Payoff delta_i (L_i(T_fix_i) - K)^+ paid at T_pay_i. Its value at the
#' fixing date is that payoff times P(T_fix_i, T_pay_i) = 1 / (1 + delta_i L_i).
#' For an RFR simulation the payoff uses the compounded rate R_i(T_pay_i) and is
#' deflated by the numeraire at T_pay_i.
#' @param sim output of lmm_simulate()
#' @param i forward index
#' @param K strike
#' @param call TRUE for a caplet, FALSE for a floorlet
#' @return list(price, se)
#' @export
price_caplet_mc <- function(sim, i, K, call = TRUE) {
  d <- sim$deltas[i]
  if (identical(sim$rate, "rfr")) {      # compounded rate known and paid at T_pay[i]
    R <- sim$settled[, i]
    pay <- d * if (call) pmax(R - K, 0) else pmax(K - R, 0)
    num_pay <- if (i < length(sim$F0)) sim$numeraire[, i + 1L] else sim$numeraire_end
    return(.lmm_mc_estimate(sim, pay / num_pay))
  }
  L <- sim$fixings[, i]
  pay <- d * if (call) pmax(L - K, 0) else pmax(K - L, 0)
  .lmm_mc_estimate(sim, pay / (1 + d * L) / sim$numeraire[, i])
}

#' Black caplet price consistent with the model's initial curve
#' @param sim output of lmm_simulate() (supplies the initial curve)
#' @param i forward index
#' @param K strike
#' @param vol_black Black caplet volatility (of L + shift for a shifted model).
#'   For an RFR simulation pass the instantaneous vol: the accrual decay is
#'   applied through rfr_caplet_vol() and the option expires at T_pay[i].
#' @param call TRUE for a caplet, FALSE for a floorlet
#' @param shift displacement; defaults to the simulation's
#' @export
price_caplet_black <- function(sim, i, K, vol_black, call = TRUE, shift = sim$shift[i]) {
  if (is.null(shift)) shift <- 0
  Te <- sim$T_fix[i]
  if (identical(sim$rate, "rfr")) {
    vol_black <- rfr_caplet_vol(vol_black, sim$T_fix[i], sim$T_pay[i]); Te <- sim$T_pay[i]
  }
  sim$P0_pay[i] * sim$deltas[i] * black_price(sim$F0[i] + shift, K + shift, vol_black, Te, call)
}

# bond prices P(T_fix_a, T_pay_j), j = a..b, from a forward vector (paths x N)
.lmm_bonds <- function(L, deltas, a, b) {
  idx <- a:b
  t(apply(1 + sweep(L[, idx, drop = FALSE], 2, deltas[idx], `*`), 1, function(x) 1 / cumprod(x)))
}

#' Time-0 forward swap rate and annuity on the model curve
#'
#' Swap over forwards a..b (start T_fix[a], end T_pay[b]); fixed coupons are
#' paid at T_pay[fixed_idx] with accruals tau_fixed.
#' @param sim output of lmm_simulate()
#' @param a,b first and last forward of the swap
#' @param fixed_idx payment indices of the fixed leg
#' @param tau_fixed fixed-leg accruals
#' @export
lmm_swap_rate0 <- function(sim, a, b, fixed_idx = a:b, tau_fixed = sim$deltas[fixed_idx]) {
  P_start <- if (a == 1) sim$P0_fix1 else sim$P0_pay[a - 1L]
  A <- sum(tau_fixed * sim$P0_pay[fixed_idx])
  list(S0 = (P_start - sim$P0_pay[b]) / A, A0 = A)
}

#' European swaption by Monte Carlo
#'
#' Expiry T_fix[a]; underlying swap over forwards a..b. At expiry every bond
#' is computed from the forward vector at T_fix[a] (not from each forward's own
#' fixing), and the payoff is deflated by the simulated numeraire.
#' @param sim output of lmm_simulate(keep_snapshots = TRUE)
#' @param a,b first and last forward of the swap (expiry = T_fix[a])
#' @param K strike
#' @param fixed_idx payment indices of the fixed leg
#' @param tau_fixed fixed-leg accruals
#' @param payer TRUE for a payer, FALSE for a receiver swaption
#' @return list(price, se)
#' @export
price_swaption_mc <- function(sim, a, b, K, fixed_idx = a:b, tau_fixed = sim$deltas[fixed_idx], payer = TRUE) {
  if (is.null(sim$snapshots)) stop("swaption pricing needs keep_snapshots = TRUE")
  stopifnot(all(fixed_idx >= a & fixed_idx <= b), max(fixed_idx) == b)
  P <- .lmm_bonds(sim$snapshots[[a]], sim$deltas, a, b)
  if (b == a) P <- matrix(P, ncol = 1)
  A <- as.numeric(P[, fixed_idx - a + 1L, drop = FALSE] %*% tau_fixed)
  float <- 1 - P[, ncol(P)]
  val <- if (payer) pmax(float - K * A, 0) else pmax(K * A - float, 0)
  .lmm_mc_estimate(sim, val / sim$numeraire[, a])
}
