#' Hull-White 1F on a time axis: curve, Jamshidian swaptions, trinomial tree
#'
#' These functions work in years on the LMM's own single curve, so the two
#' models can be compared on exactly the same instrument. The short rate is
#' r(t) = x(t) + alpha(t) with dx = -a x dt + sigma dW, x(0) = 0.
#'
#' Tree: Hull & White (1994). Node spacing dx = sigma sqrt(3 dt), branching
#' switches at jmax = ceiling(0.184 / (a dt)), and alpha is fitted step by step
#' with Arrow-Debreu prices so that every grid-date discount factor is repriced
#' exactly.
#'
#' Swaption: Jamshidian. Under the T_e-forward measure x(T_e) ~ N(0, v),
#' v = sigma^2 (1 - exp(-2 a T_e)) / (2 a), and
#' P(T_e, T_i) = P0(T_i) / P0(T_e) * exp(-B_i x - B_i^2 v / 2).
#' @name hw1f_time
NULL

#' Discount function of the LMM's initial curve
#'
#' Log-linear in discount factors between the nodes 0, T_fix[1], T_pay[...];
#' flat-forward beyond the last node.
#' @param tenor list(F0, deltas, T_fix, T_pay)
#' @param P0_fix1 discount factor to the first fixing
#' @return function(t) of discount factors
#' @export
lmm_discount_function <- function(tenor, P0_fix1 = 1) {
  tt <- c(0, tenor$T_fix[1], tenor$T_pay)
  lp <- log(c(1, P0_fix1, P0_fix1 / cumprod(1 + tenor$deltas * tenor$F0)))
  if (tenor$T_fix[1] <= 0) { tt <- tt[-1]; lp <- lp[-1] }
  n <- length(tt); slope_end <- (lp[n] - lp[n - 1]) / (tt[n] - tt[n - 1])
  function(t) {
    out <- stats::approx(tt, lp, xout = pmin(t, tt[n]))$y
    exp(ifelse(t > tt[n], lp[n] + slope_end * (t - tt[n]), out))
  }
}

#' HW1F payer swaption by Jamshidian (time axis)
#'
#' @param P0 discount function (e.g. lmm_discount_function())
#' @param a,sigma mean reversion and short-rate vol
#' @param Te expiry (years)
#' @param pay_t fixed-leg payment times
#' @param tau fixed-leg accruals
#' @param K strike
#' @return price per unit notional
#' @export
hw1f_swaption_jamshidian <- function(P0, a, sigma, Te, pay_t, tau, K) {
  v <- sigma^2 * (1 - exp(-2 * a * Te)) / (2 * a)
  B <- (1 - exp(-a * (pay_t - Te))) / a
  Fb <- P0(pay_t) / P0(Te)
  cc <- K * tau; cc[length(cc)] <- cc[length(cc)] + 1
  f <- function(x) sum(cc * Fb * exp(-B * x - 0.5 * B^2 * v)) - 1
  xs <- stats::uniroot(f, c(-1, 1), extendInt = "downX", tol = 1e-14)$root
  Kb <- Fb * exp(-B * xs - 0.5 * B^2 * v)
  P0(Te) * sum(cc * vapply(seq_along(B), function(i) black_price(Fb[i], Kb[i], B[i] * sqrt(v), 1, call = FALSE), numeric(1)))
}

#' Hull-White trinomial tree fitted to a discount function
#'
#' @param P0 discount function
#' @param a,sigma mean reversion and short-rate vol
#' @param T_max last time of the tree
#' @param dt time step (T_max / dt should be an integer)
#' @return list(dt, n, jmax, dx, alpha, p (3-column matrix per node j, from
#'   the highest to the lowest child), k (middle child index per j))
#' @export
hw1f_tree <- function(P0, a, sigma, T_max, dt) {
  n <- as.integer(round(T_max / dt))
  if (abs(n * dt - T_max) > 1e-9) stop("T_max must be a whole number of steps")
  dx <- sigma * sqrt(3 * dt); M <- -a * dt
  jmax <- max(1L, as.integer(ceiling(0.184 / (a * dt))))
  js <- -jmax:jmax; nj <- length(js)
  p <- matrix(0, nj, 3); k <- js
  for (r in seq_len(nj)) {
    j <- js[r]; q <- j^2 * M^2
    if (j == jmax) {
      k[r] <- j - 1L; p[r, ] <- c(7 / 6 + (q + 3 * j * M) / 2, -1 / 3 - q - 2 * j * M, 1 / 6 + (q + j * M) / 2)
    } else if (j == -jmax) {
      k[r] <- j + 1L; p[r, ] <- c(1 / 6 + (q - j * M) / 2, -1 / 3 - q + 2 * j * M, 7 / 6 + (q - 3 * j * M) / 2)
    } else p[r, ] <- c(1 / 6 + (q + j * M) / 2, 2 / 3 - q, 1 / 6 + (q - j * M) / 2)
  }
  alpha <- numeric(n); Q <- numeric(nj); Q[jmax + 1L] <- 1
  for (m in seq_len(n)) {
    alpha[m] <- (log(sum(Q * exp(-js * dx * dt))) - log(P0(m * dt))) / dt
    disc <- Q * exp(-(alpha[m] + js * dx) * dt)
    Qn <- numeric(nj)
    for (c in 1:3) {
      tgt <- k + (2L - c) + jmax + 1L                      # child row: up, middle, down
      s <- rowsum(disc * p[, c], tgt); rr <- as.integer(rownames(s))
      Qn[rr] <- Qn[rr] + s[, 1]
    }
    Q <- Qn
  }
  list(dt = dt, n = n, jmax = jmax, dx = dx, js = js, alpha = alpha, p = p, k = k)
}

# one step back on the tree: values at step m (time m*dt) from values at m+1
.hw_tree_back <- function(tr, V, m) {
  jm <- tr$jmax; r <- tr$k + jm + 1L
  cont <- tr$p[, 1] * V[r + 1L] + tr$p[, 2] * V[r] + tr$p[, 3] * V[r - 1L]
  cont * exp(-(tr$alpha[m + 1L] + tr$js * tr$dx) * tr$dt)
}

#' Bermudan (or European) payer swaption on the HW1F tree
#'
#' Exercise at `ex_t` into the swap paying fixed coupons tau * K at the
#' `pay_t` after the exercise date and receiving floating (worth 1 - final
#' bond at exercise). A single exercise date gives the European.
#' @param tree output of hw1f_tree() (its grid must contain ex_t and pay_t)
#' @param ex_t exercise times
#' @param pay_t,tau fixed-leg payment times and accruals (of the longest swap)
#' @param K strike
#' @return price per unit notional
#' @export
hw1f_bermudan_tree <- function(tree, ex_t, pay_t, tau, K) {
  step <- function(t) { s <- round(t / tree$dt); if (any(abs(s * tree$dt - t) > 1e-9)) stop("dates must lie on the tree grid"); as.integer(s) }
  se <- step(ex_t); sp <- step(pay_t)
  if (max(sp) > tree$n) stop("tree too short")
  cc <- K * tau; cc[length(cc)] <- cc[length(cc)] + 1
  nj <- length(tree$js)
  W <- numeric(nj)          # value of fixed coupons (plus final notional) paid after the current step
  V <- numeric(nj)          # Bermudan value
  for (m in max(sp):0) {
    if (m < max(sp)) { W <- .hw_tree_back(tree, W, m); V <- .hw_tree_back(tree, V, m) }
    if (m %in% se) V <- pmax(V, 1 - W)                     # coupons strictly after the exercise date
    if (m %in% sp) W <- W + sum(cc[sp == m])
  }
  V[tree$jmax + 1L]
}

#' Calibrate HW1F (a, sigma) to swaption vols on a time axis
#'
#' @param P0 discount function
#' @param targets data.frame(Te, vol) plus list-column-free inputs `legs`
#' @param legs list of list(pay_t, tau), one per target
#' @param a_fixed if given, only sigma is fitted
#' @return list(a, sigma, rmse_bp, model_vol)
#' @export
calibrate_hw1f_t <- function(P0, targets, legs, a_fixed = NULL) {
  ann <- vapply(legs, function(l) sum(l$tau * P0(l$pay_t)), numeric(1))
  S0 <- vapply(seq_along(legs), function(i) (P0(targets$Te[i]) - P0(tail(legs[[i]]$pay_t, 1))) / ann[i], numeric(1))
  mvols <- function(a, s) vapply(seq_along(legs), function(i) {
    pr <- hw1f_swaption_jamshidian(P0, a, s, targets$Te[i], legs[[i]]$pay_t, legs[[i]]$tau, S0[i])
    v <- implied_vol_black(pr, ann[i], S0[i], S0[i], targets$Te[i]); if (is.na(v)) 10 else v
  }, numeric(1))
  if (is.null(a_fixed)) {
    obj <- function(p) sum((mvols(exp(p[1]), exp(p[2])) - targets$vol)^2)
    o <- stats::optim(log(c(0.05, 0.01)), obj, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 2000))
    a <- exp(o$par[1]); s <- exp(o$par[2])
  } else {
    a <- a_fixed
    s <- exp(stats::optimize(function(ls) sum((mvols(a, exp(ls)) - targets$vol)^2), log(c(1e-4, 0.1)), tol = 1e-12)$minimum)
  }
  mv <- mvols(a, s)
  list(a = a, sigma = s, rmse_bp = sqrt(mean((mv - targets$vol)^2)) * 1e4, model_vol = mv, S0 = S0, annuity = ann)
}

#' Rescale LMM vols so co-terminal swaptions hit target vols
#'
#' Forwards are grouped by fixed-leg period: group g holds the forwards of the
#' swap's g-th fixed period. Swaption e_g depends on groups g..G only, so the
#' multipliers are solved one at a time from the last expiry backwards
#' (Hull-White 2000 vols), which makes the fit exact.
#' @param tenor tenor structure
#' @param ex_idx exercise (expiry) indices of the co-terminal swaptions
#' @param b last forward
#' @param m float periods per fixed coupon
#' @param vol base vol (vector or function of t)
#' @param rho correlation matrix
#' @param target_vols target Black vols, one per expiry
#' @param P0_fix1 discount factor to the first fixing
#' @return list(vol = function(t), k = multiplier per forward)
#' @export
lmm_coterminal_rescale <- function(tenor, ex_idx, b, m, vol, rho, target_vols, P0_fix1 = 1) {
  N <- length(tenor$F0); kk <- rep(1, N)
  base <- if (is.function(vol)) vol else { v0 <- vol; function(t) v0 }
  for (g in rev(seq_along(ex_idx))) {
    e <- ex_idx[g]; grp <- e:(if (g < length(ex_idx)) ex_idx[g + 1L] - 1L else b)
    leg <- lmm_fixed_leg(e, b, tenor$deltas, m)
    f <- function(x) { k2 <- kk; k2[grp] <- x
      swaption_vol_hw2000(tenor, e, b, function(t) base(t) * k2, rho, leg$idx, leg$tau, P0_fix1)$vol - target_vols[g] }
    kk[grp] <- stats::uniroot(f, c(0.05, 5), tol = 1e-12)$root
  }
  force(kk)
  list(vol = function(t) base(t) * kk, k = kk)
}
