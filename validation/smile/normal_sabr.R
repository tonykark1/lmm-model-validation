# One expiry and swap tenor at a time. Rates and normal volatilities in decimals.
# Hagan et al. (2002), beta = 0. No positive-rate restriction.
normal_sabr <- function(F, K, T, alpha, rho, nu) {
  stopifnot(length(F) == 1L, length(T) == 1L, length(alpha) == 1L,
            length(rho) == 1L, length(nu) == 1L, length(K) > 0L,
            all(is.finite(c(F, K, T, alpha, rho, nu))),
            T >= 0, alpha > 0, abs(rho) < 1, nu >= 0)
  z <- nu * (F - K) / alpha
  scale <- sqrt(1 - rho^2)
  # asinh avoids cancellation in the negative wing.
  x <- asinh((z - rho) / scale) + atanh(rho)
  ratio <- 1 - rho * z / 2 + (2 - 3 * rho^2) * z^2 / 12
  i <- abs(z) > 1e-5
  ratio[i] <- z[i] / x[i]
  correction <- 1 + (2 - 3 * rho^2) * nu^2 * T / 24
  if (correction <= 0) stop("Nonpositive SABR time correction")
  alpha * ratio * correction
}

# A is the discounted fixed-leg annuity per unit rate, not per bp.
normal_swaption <- function(F, K, T, vol, A = 1, payer = TRUE) {
  stopifnot(length(F) == 1L, length(T) == 1L, length(A) == 1L, length(K) > 0L,
            length(vol) %in% c(1L, length(K)), is.logical(payer), length(payer) == 1L,
            !is.na(payer), all(is.finite(c(F, K, T, vol, A))), T >= 0, all(vol >= 0), A > 0)
  A * vapply(seq_along(K), function(i)
    bachelier_price(F, K[i], if (length(vol) == 1L) vol else vol[i], T, payer), numeric(1))
}

# Each diagnostic is attributed to the rightmost strike of the offending stencil.
check_payer_slice <- function(F, K, price, A = 1, tol = 1e-10) {
  stopifnot(length(F) == 1L, length(A) == 1L, A > 0, length(K) >= 3L,
            length(price) == length(K), !anyDuplicated(K), length(tol) == 1L, tol >= 0,
            all(is.finite(c(F, K, price, A, tol))))
  i <- order(K)
  k <- K[i]
  p <- price[i] / A
  slopes <- diff(p) / diff(k)
  data.frame(K = k, normalized_price = p, slope = c(NA_real_, slopes),
             below_intrinsic = p < pmax(F - k, 0) - tol,
             vertical = c(FALSE, slopes < -1 - tol | slopes > tol),
             butterfly = c(FALSE, FALSE, diff(slopes) < -tol))
}

slice_pass <- function(checks) !any(checks$below_intrinsic | checks$vertical | checks$butterfly)

fit_normal_sabr <- function(F, K, T, vol, weights = rep(1, length(K))) {
  stopifnot(length(K) >= 3L, !anyDuplicated(K), length(F) == 1L, length(T) == 1L,
            length(vol) == length(K), length(weights) == length(K),
            all(is.finite(c(F, K, T, vol, weights))), T > 0, all(vol > 0), all(weights > 0))
  atm <- vol[which.min(abs(K - F))]
  # Parameters are relative log-alpha, rho and nu * sqrt(T).
  objective <- function(p) {
    est <- normal_sabr(F, K, T, atm * exp(p[1]), p[2], p[3] / sqrt(T))
    weighted.mean(((est - vol) * 1e4)^2, weights)
  }
  lower <- c(-4, -.995, 0)
  upper <- c(4, .995, 3)
  candidates <- lapply(c(-.6, 0, .6), function(r)
    nlminb(c(0, r, .5), objective, lower = lower, upper = upper,
           control = list(rel.tol = 1e-8, abs.tol = 1e-16)))
  good <- Filter(function(x) x$convergence == 0L && is.finite(x$objective), candidates)
  if (!length(good)) stop("No SABR optimizer start converged")
  best <- good[[which.min(vapply(good, function(x) x$objective, numeric(1)))]]
  p <- best$par
  alpha <- atm * exp(p[1])
  nu <- p[3] / sqrt(T)
  grid <- sort(unique(c(K, seq(min(K), max(K), length.out = 201))))
  # Eliminate near-identical generated knots without dropping observed strikes.
  grid <- sort(c(K, grid[vapply(grid, function(k) min(abs(k - K)) > 1e-10, logical(1))]))
  model <- function(k) normal_sabr(F, k, T, alpha, p[2], nu)
  list(alpha = alpha, rho = p[2], nu = nu, rmse_bp = sqrt(best$objective),
       boundary = any(p - lower < 1e-5 | upper - p < 1e-5),
       residuals = data.frame(K = K, vol = vol, fitted = model(K), error_bp = 1e4 * (model(K) - vol)),
       quotes = check_payer_slice(F, K, normal_swaption(F, K, T, vol)),
       fitted_grid = check_payer_slice(F, grid, normal_swaption(F, grid, T, model(grid))))
}
