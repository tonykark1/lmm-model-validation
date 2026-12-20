source("R/vol_black.R")
source("validation/smile/normal_sabr.R")

F <- -.002
K <- F + c(-150, -100, -50, -20, 0, 20, 50, 100, 150) / 1e4
T <- 2
A <- 4.7
v <- normal_sabr(F, K, T, .008, -.3, .45)
p <- normal_swaption(F, K, T, v, A)
r <- normal_swaption(F, K, T, v, A, FALSE)
stopifnot(max(abs(p - r - A * (F - K))) < 1e-12,
          abs(p[5] - A * v[5] * sqrt(T / (2 * pi))) < 1e-14,
          all(normal_sabr(F, K, T, .008, .7, 0) == .008),
          slice_pass(check_payer_slice(F, rev(K), rev(p), A)),
          all(normal_swaption(F, K, 0, v) == pmax(F - K, 0)))
bad <- check_payer_slice(0, c(-1, 0, 1), c(.9, 1.2, 0))
stopifnot(bad$below_intrinsic[1], all(bad$vertical[2:3]), bad$butterfly[3],
          !slice_pass(bad))
holdout <- c(2, 8)
fit <- fit_normal_sabr(F, K[-holdout], T, v[-holdout])
prediction <- normal_sabr(F, K[holdout], T, fit$alpha, fit$rho, fit$nu)
stopifnot(fit$rmse_bp < 1e-4, max(abs(prediction - v[holdout])) < 1e-8,
          slice_pass(fit$quotes), slice_pass(fit$fitted_grid), !fit$boundary)
print(fit[c("alpha", "rho", "nu", "rmse_bp")])
