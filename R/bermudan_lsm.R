#' Fixed leg of a swap over forwards e..b
#'
#' Fixed coupons every `m` float periods, counted back from the end `b`;
#' each fixed accrual is the sum of the float accruals it covers.
#' @param e,b first and last forward of the swap
#' @param deltas float accruals
#' @param m float periods per fixed coupon
#' @return list(idx = payment indices, tau = accruals)
#' @export
lmm_fixed_leg <- function(e, b, deltas, m = 1L) {
  n <- b - e + 1L
  if (n %% m != 0) stop(sprintf("swap e=%d..b=%d is not a whole number of fixed periods (m=%d)", e, b, m))
  idx <- seq(e + m - 1L, b, by = m)
  tau <- vapply(idx, function(j) sum(deltas[(j - m + 1L):j]), numeric(1))
  list(idx = idx, tau = tau)
}

# exercise value (deflated) and swap rate at exercise date e from a forward
# matrix L (paths x N), the numeraire at e and the strike
.berm_state <- function(L, numeraire_e, deltas, e, b, K, m) {
  leg <- lmm_fixed_leg(e, b, deltas, m)
  P <- .lmm_bonds(L, deltas, e, b)
  if (b == e) P <- matrix(P, ncol = 1)
  A <- as.numeric(P[, leg$idx - e + 1L, drop = FALSE] %*% leg$tau)
  float <- 1 - P[, ncol(P)]
  list(S = float / A, ex = pmax(float - K * A, 0) / numeraire_e, first = L[, e], last = L[, b])
}

.berm_basis <- function(S, K, scale) { x <- (S - K) / scale; cbind(1, x, x^2, x^3) }

# state variables of the "ends" rule: swap rate, first and last remaining forward
.berm_ends_state <- function(st, i) cbind(st$S[i], st$first[i], st$last[i])

# cubic in the swap rate, plus both forwards with all squares and cross terms.
# `scale` holds the mean and sd of each variable on the fitting paths.
.berm_ends_basis <- function(X, scale) {
  Z <- sweep(sweep(X, 2, scale$mean), 2, scale$sd, "/")
  s <- Z[, 1]; u <- Z[, 2]; v <- Z[, 3]
  cbind(1, s, s^2, s^3, u, v, s * u, s * v, u^2, u * v, v^2, deparse.level = 0)
}

# ridge regression: minimises mean squared error + ridge * |coef|^2, intercept not penalised
.berm_ridge <- function(X, y, ridge) {
  p <- ncol(X)
  pen <- diag(sqrt(ridge * nrow(X)), p); pen[1, 1] <- 0
  qr.solve(rbind(X, pen), c(y, rep(0, p)))
}

# regression of the deflated future cash flow y on the state at paths i.
# Returns the coefficients and scaling stored in the policy for one date.
.berm_fit <- function(rule, st, i, y, K, ridge) {
  if (rule == "swap") {
    sc <- max(stats::sd(st$S[i]), 1e-12)
    return(list(coef = qr.solve(.berm_basis(st$S[i], K, sc), y), scale = sc))
  }
  X <- .berm_ends_state(st, i)
  sc <- list(mean = colMeans(X), sd = pmax(apply(X, 2, stats::sd), 1e-12))
  list(coef = .berm_ridge(.berm_ends_basis(X, sc), y, ridge), scale = sc)
}

# continuation value at paths i under a fitted policy, exercise date `key`
.berm_continuation <- function(policy, key, st, i) {
  sc <- policy$scale[[key]]
  B <- if (identical(policy$rule, "ends")) .berm_ends_basis(.berm_ends_state(st, i), sc) else .berm_basis(st$S[i], policy$K, sc)
  as.numeric(B %*% policy$coef[[key]])
}

#' Bermudan payer swaption by Longstaff-Schwartz on LMM paths
#'
#' Exercise is allowed at the fixing dates T_fix[e], e in `ex_idx`, into the
#' co-terminal swap over forwards e..b. All values are deflated by the
#' simulated numeraire, so the continuation value is the conditional
#' expectation of the deflated future cash flow. The regression uses
#' in-the-money paths only.
#'
#' Two rules are available. `"swap"` regresses on (1, x, x^2, x^3), x = scaled
#' (S - K), so it sees the swap rate only. `"ends"` also sees the first and
#' last remaining forward: a cubic in the swap rate plus both forwards with all
#' squares and cross terms (11 coefficients). It helps when forwards are
#' imperfectly correlated, because the swap rate is then not a sufficient state.
#' A date with too few in-the-money paths (10 for `"swap"`, 22 for `"ends"`) gets
#' a constant continuation value.
#'
#' The fitted exercise policy is returned, so it can be applied to fresh
#' paths (an out-of-sample lower bound) or used for the Andersen-Broadie
#' upper bound (bermudan_upper_bound_ab).
#'
#' @param sim output of lmm_simulate(keep_snapshots = TRUE)
#' @param ex_idx exercise indices (increasing)
#' @param b last forward of the underlying swap
#' @param K strike
#' @param m fixed coupon every m float periods
#' @param policy optional policy from an earlier call; if given, no regression
#'   is done and the policy is applied as is
#' @param rule exercise rule to fit, `"swap"` (default) or `"ends"`. A policy
#'   keeps the rule it was fitted with
#' @param ridge penalty of the `"ends"` regression on standardised variables.
#'   Not used by `"swap"`
#' @return list(price, se, exercise_share, policy)
#' @export
price_bermudan_lsm <- function(sim, ex_idx, b, K, m = 1L, policy = NULL,
                               rule = c("swap", "ends"), ridge = 1e-4) {
  chosen <- !missing(rule); rule <- match.arg(rule)
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) stop("ridge must be one non-negative number")
  if (is.null(sim$snapshots)) stop("Bermudan pricing needs keep_snapshots = TRUE")
  ex_idx <- sort(as.integer(ex_idx))
  fit <- is.null(policy)
  if (fit) {
    policy <- list(ex_idx = ex_idx, b = b, K = K, m = m, rule = rule, coef = list(), scale = list())
  } else if (chosen && rule != (if (is.null(policy$rule)) "swap" else policy$rule)) {
    stop("`rule` differs from the rule the policy was fitted with")
  }
  min_itm <- if (rule == "ends") 22L else 10L          # two paths per coefficient for "ends"
  n <- sim$n_paths
  cf <- rep(0, n)
  ex_time <- rep(NA_integer_, n)
  for (e in rev(ex_idx)) {
    st <- .berm_state(sim$snapshots[[e]], sim$numeraire[, e], sim$deltas, e, b, K, m)
    itm <- which(st$ex > 0)
    key <- as.character(e)
    if (e == max(ex_idx)) {
      exercise <- itm
    } else {
      if (fit) {
        f <- if (length(itm) > min_itm) .berm_fit(rule, st, itm, cf[itm], K, ridge)
        else if (rule == "swap") list(coef = c(mean(cf), 0, 0, 0), scale = 1)
        else list(coef = c(mean(cf), rep(0, 10)), scale = list(mean = rep(0, 3), sd = rep(1, 3)))
        policy$coef[[key]] <- f$coef; policy$scale[[key]] <- f$scale
      }
      cont <- .berm_continuation(policy, key, st, itm)
      exercise <- itm[st$ex[itm] > cont]
    }
    cf[exercise] <- st$ex[exercise]
    ex_time[exercise] <- e
  }
  est <- .lmm_mc_estimate(sim, cf)
  c(est, list(exercise_share = table(factor(ex_time, levels = ex_idx)) / n, policy = policy))
}

#' Restart the LMM at a fixing date from a given forward vector
#'
#' Simulates forwards e..N from time T_fix[e] (forward e is fixing now) with
#' initial values `state` (length N - e + 1). Terminal measure only, so the
#' inner deflated values are in the same units as the outer ones.
#' @keywords internal
.lmm_restart <- function(sim, e, state, n_paths, seed = NULL, steps_per_period = 2L) {
  N <- length(sim$F0); idx <- e:N
  lmm_simulate(state, sim$deltas[idx], sim$T_fix[idx] - sim$T_fix[e], sim$T_pay[idx] - sim$T_fix[e],
               vol = sim$vol_inner(idx, sim$T_fix[e]), rho = sim$rho[idx, idx], n_paths = n_paths,
               steps_per_period = steps_per_period, measure = "terminal", antithetic = TRUE,
               P0_fix1 = 1, seed = seed)
}

#' Andersen-Broadie upper bound for a Bermudan swaption
#'
#' Builds the martingale from the LSM policy's value process, estimated by
#' inner simulations restarted at every exercise date of every outer path,
#' and returns upper = lower + E[max_k (Z_k - M_k)] (all deflated).
#'
#' This is the expensive part of Bermudan validation: n_outer x (number of
#' exercise dates) inner simulations of n_inner paths each.
#'
#' @param sim_outer fresh outer paths (terminal measure, keep_snapshots = TRUE),
#'   created with lmm_simulate(..., vol) where vol is stored for restarts
#' @param policy policy from price_bermudan_lsm()
#' @param lower lower-bound price on the same N0 scale (e.g. out-of-sample LSM)
#' @param n_outer number of outer paths used (<= sim_outer$n_paths)
#' @param n_inner inner paths per restart
#' @param vol the vol argument used for the outer simulation (vector or function)
#' @param steps_per_period time steps per period in the inner simulations
#' @param seed base seed for the inner simulations
#' @return list(upper, gap, gap_se, n_outer, n_inner)
#' @export
bermudan_upper_bound_ab <- function(sim_outer, policy, lower, n_outer = 200L, n_inner = 200L,
                                    vol, steps_per_period = 2L, seed = 1L) {
  if (isTRUE(sim_outer$regime[1] > 0)) stop("nested simulation cannot restart switching regimes")
  if (sim_outer$measure != "terminal") stop("the upper bound is implemented for the terminal measure only")
  sim_outer$vol_inner <- function(idx, t0) {
    if (is.function(vol)) function(t) vol(t + t0)[idx] else vol[idx]
  }
  ex <- policy$ex_idx; b <- policy$b; K <- policy$K; m <- policy$m
  n_outer <- min(n_outer, sim_outer$n_paths)
  L0 <- lower / sim_outer$N0                       # deflated time-0 value of the policy
  # value of following the policy from exercise date e onwards, starting at the
  # state of one outer path; `from_next` = continuation (skip exercise at e)
  policy_value_inner <- function(p, e, from_next, s) {
    state <- sim_outer$snapshots[[e]][p, e:length(sim_outer$F0)]
    inner <- .lmm_restart(sim_outer, e, state, n_inner, seed = s, steps_per_period = steps_per_period)
    later <- ex[ex > e] - e + 1L
    if (!length(later)) return(0)
    pol <- policy; pol$ex_idx <- later; pol$b <- b - e + 1L
    names(pol$coef) <- as.character(as.integer(names(pol$coef)) - e + 1L)
    names(pol$scale) <- names(pol$coef)
    # inner numeraire is P(t, T_N) like the outer one, so deflated values add up directly;
    # the inner price carries N0 = P(T_e, T_N) (outer numeraire at e), so divide it out
    v <- price_bermudan_lsm(inner, later, pol$b, K, m, policy = pol)
    v$price / inner$N0
  }
  gaps <- numeric(n_outer)
  for (p in seq_len(n_outer)) {
    M <- 0; L_prev <- L0; ex_prev <- FALSE; Q_prev <- NA_real_; best <- -Inf
    for (k in seq_along(ex)) {
      e <- ex[k]
      st <- .berm_state(sim_outer$snapshots[[e]][p, , drop = FALSE], sim_outer$numeraire[p, e], sim_outer$deltas, e, b, K, m)
      Z <- st$ex
      Q <- if (k < length(ex)) policy_value_inner(p, e, TRUE, seed * 1e6 + p * 100 + k) else 0
      exercise_now <- if (k == length(ex)) Z > 0 else {
        key <- as.character(e)
        Z > 0 && Z > .berm_continuation(policy, key, st, 1L)
      }
      L <- if (exercise_now) Z else Q
      # martingale increment: L_k - L_{k-1}, minus the drift when the policy stopped at k-1
      M <- M + (L - L_prev) - if (ex_prev) (Q_prev - L_prev) else 0
      best <- max(best, Z - (L0 + M))       # pi_k = L_0 + M_k tracks the value process
      L_prev <- L; ex_prev <- exercise_now; Q_prev <- Q
    }
    gaps[p] <- best
  }
  gap <- mean(gaps) * sim_outer$N0
  list(upper = lower + gap, gap = gap, gap_se = stats::sd(gaps) / sqrt(n_outer) * sim_outer$N0,
       n_outer = n_outer, n_inner = n_inner, gaps_deflated = gaps, N0 = sim_outer$N0)
}
