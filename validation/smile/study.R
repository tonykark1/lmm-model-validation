# Run from the package root. The default file is an external test fixture.
source("R/vol_black.R")
source("validation/smile/normal_sabr.R")
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else "validation/free_data/normal.csv"
q <- read.csv(input)
stopifnot(nrow(q) > 0, all(c("expiry", "tenor", "moneyness", "vol") %in% names(q)),
          all(is.finite(as.matrix(q[c("expiry", "tenor", "moneyness", "vol")]))),
          all(q$expiry > 0), all(q$tenor > 0), all(q$vol > 0))

# Normal SABR with beta zero is translation invariant. Use strike offsets and F=0.
study_slice <- function(x) {
  x <- x[order(x$moneyness), ]
  k <- x$moneyness
  v <- x$vol
  t <- x$expiry[1]
  stopifnot(length(k) >= 5L, min(k) < 0, max(k) > 0, any(k == 0))
  fit <- fit_normal_sabr(0, k, t, v)
  wings <- c(1L, length(k))
  inner <- fit_normal_sabr(0, k[-wings], t, v[-wings])
  pred <- normal_sabr(0, k[wings], t, inner$alpha, inner$rho, inner$nu)
  rmse <- function(err) sqrt(mean((err * 1e4)^2))
  data.frame(expiry = t, tenor = x$tenor[1], n = length(k),
             alpha = fit$alpha, rho = fit$rho, nu = fit$nu, boundary = fit$boundary,
             quote_pass = slice_pass(fit$quotes), grid_pass = slice_pass(fit$fitted_grid),
             fit_bp = fit$rmse_bp, wing_bp = rmse(pred - v[wings]),
             flat_wing_bp = rmse(v[k == 0] - v[wings]), inner_boundary = inner$boundary)
}
result <- do.call(rbind, lapply(split(q, list(q$expiry, q$tenor), drop = TRUE), study_slice))
rownames(result) <- NULL
print(result, digits = 4)
cat("Pooled normal volatility RMSE (bp)\n")
print(c(fit = sqrt(weighted.mean(result$fit_bp^2, result$n)),
        held_out_wings = sqrt(mean(result$wing_bp^2)),
        flat_ATM_held_out_wings = sqrt(mean(result$flat_wing_bp^2))))
if (length(args) >= 2L) write.csv(result, args[2], row.names = FALSE)
