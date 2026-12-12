# Validation figures -> docs/figures/*.png   (run from the repo root)
suppressMessages(library(rateslmm))
out <- "docs/figures"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
col <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
setup <- function(file, w = 1600, h = 950) {
  png(file.path(out, file), width = w, height = h, res = 200, bg = "#fcfcfb")
  par(mar = c(4.2, 4.6, 3.2, 1.2), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      fg = col["ink2"], las = 1, cex.main = 1.05, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.8, 0.6, 0))
}
gridlines <- function(y) abline(h = y, col = col["grid"], lwd = 1)
legend_top <- function(labels, cols, lty = 1, pch = NA, lwd = 2)
  legend("topright", labels, col = ifelse(is.na(pch), cols, "#fcfcfb"), pt.bg = cols, lty = lty, pch = pch,
         lwd = lwd, pt.cex = 1.4, bty = "n", cex = 0.85, text.col = col["ink"])

ext <- function(f) read.csv(system.file("extdata", f, package = "rateslmm"))
val <- as.Date("2025-01-02")
disc <- ois_bootstrap(ext("ois_example.csv"), val)
p3 <- projection_curve_bootstrap(disc, val, float_freq = "3M", deposits = ext("deposits_3m.csv"), swaps = ext("swaps_3m.csv"))
p6 <- projection_curve_bootstrap(disc, val, float_freq = "6M", deposits = ext("deposits_6m.csv"), swaps = ext("swaps_6m.csv"))
spot <- disc$meta$spot_date
yrs <- function(d) as.numeric(as.Date(d) - spot) / 365

# 1. curves -------------------------------------------------------------
setup("01_curves.png")
g <- seq(spot + 7, spot + 3650, by = 7)
zero <- -log(disc$interpolate(g)) / yrs(g) * 100
fw <- function(p) list(x = c(yrs(p$forwards$start), yrs(tail(p$forwards$end, 1))), y = c(p$forwards$F, tail(p$forwards$F, 1)) * 100)
f3 <- fw(p3); f6 <- fw(p6)
yl <- range(c(zero, f3$y, f6$y)); yl <- yl + c(-0.05, 0.05) * diff(yl)
plot(NA, xlim = c(0, 10), ylim = yl, xlab = "Maturity (years)", ylab = "Rate (%)",
     main = "OIS zero curve and bootstrapped 3M / 6M projection forwards")
gridlines(pretty(yl))
lines(yrs(g), zero, col = col["blue"], lwd = 2)
lines(f3$x, f3$y, type = "s", col = col["orange"], lwd = 2)
lines(f6$x, f6$y, type = "s", col = col["aqua"], lwd = 2)
points(yrs(disc$nodes$date[-1]), disc$nodes$zero[-1] * 100, pch = 21, bg = col["blue"], col = "#fcfcfb", cex = 1.1, lwd = 1.5)
legend("bottomright", c("OIS zero rate (pillars as dots)", "3M forward (flat between pillars)", "6M forward"),
       col = col[c("blue", "orange", "aqua")], lwd = 2, bty = "n", cex = 0.85, text.col = col["ink"])
dev.off()

# 2. caplet vols ---------------------------------------------------------
tn <- tenor_from_projection(p3$forwards, val)
P <- disc$interpolate(tn$ends)
caps <- ext("cap_vols_illustrative.csv")
st <- strip_caplet_vols(tn, P, caps)
cal <- calibrate_abcd(tn$T_fix, st$vol)
setup("02_caplet_calibration.png")
ok <- !is.na(st$vol)
yl <- range(c(st$vol[ok], caps$vol, cal$fit_vols[ok])) * 100; yl <- yl + c(-0.08, 0.08) * diff(yl)
plot(NA, xlim = c(0, 10), ylim = yl, xlab = "Caplet fixing (years)", ylab = "Black vol (%)",
     main = sprintf("Caplet vols: stripped from caps vs abcd fit (RMSE %.0f vol bp; k_i make it exact)", cal$rmse_bp))
gridlines(pretty(yl))
lines(tn$T_fix[ok], st$vol[ok] * 100, type = "s", col = col["blue"], lwd = 2)
tt <- seq(0.05, 10, by = 0.05)
lines(tt, abcd_caplet_vol(tt, cal$par) * 100, col = col["orange"], lwd = 2)
points(caps$maturity, caps$vol * 100, pch = 21, bg = col["aqua"], col = "#fcfcfb", cex = 1.4, lwd = 1.5)
legend_top(c("Stripped caplet vols", "abcd fit", "Flat cap quotes (illustrative)"), col[c("blue", "orange", "aqua")],
           lty = c(1, 1, NA), pch = c(NA, NA, 21), lwd = c(2, 2, NA))
mtext(sprintf("a=%.3f  b=%.3f  c=%.3f  d=%.3f", cal$par[1], cal$par[2], cal$par[3], cal$par[4]),
      side = 1, line = -1.4, adj = 0.02, cex = 0.8, col = col["ink2"])
dev.off()

# 3. MC convergence ------------------------------------------------------
k <- ifelse(is.na(cal$k), 1, cal$k)
vf <- lmm_abcd_vol_fun(cal$par, tn$T_fix, k)
i <- 20L; K <- tn$F0[i]
ns <- c(500, 1000, 2000, 4000, 8000, 16000, 32000, 64000)
res <- t(sapply(ns, function(n) {
  sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vf, beta = 0.1, n_paths = n,
                      steps_per_period = 2L, antithetic = TRUE, seed = 7L, keep_snapshots = TRUE)
  mc <- price_caplet_mc(sim, i, K)
  c(mc$price, mc$se, price_caplet_black(sim, i, K, st$vol[i]))
}))
bp <- 1e4
png(file.path(out, "03_mc_convergence.png"), width = 2000, height = 900, res = 200, bg = "#fcfcfb")
par(mfrow = c(1, 2), mar = c(4.2, 4.8, 3.2, 1), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
    fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n", tcl = -0.25, mgp = c(3, 0.6, 0))
yl <- range(c(res[, 1] - 2 * res[, 2], res[, 1] + 2 * res[, 2])) * bp
plot(NA, log = "x", xlim = range(ns), ylim = yl, xlab = "Paths (log scale)", ylab = "Price (bp of notional)",
     main = sprintf("5y ATM caplet: MC price +/- 2 SE vs Black"))
gridlines(pretty(yl))
abline(h = res[1, 3] * bp, col = col["orange"], lwd = 2)
segments(ns, (res[, 1] - 2 * res[, 2]) * bp, ns, (res[, 1] + 2 * res[, 2]) * bp, col = col["blue"], lwd = 2)
points(ns, res[, 1] * bp, pch = 21, bg = col["blue"], col = "#fcfcfb", cex = 1.2, lwd = 1.5)
legend("topright", c("MC estimate, 95% interval", "Black (stripped vol)"), col = col[c("blue", "orange")],
       lty = c(1, 1), pch = c(21, NA), pt.bg = col["blue"], lwd = 2, bty = "n", cex = 0.8, text.col = col["ink"])
plot(ns, res[, 2] * bp, log = "xy", type = "n", xlab = "Paths (log scale)", ylab = "Standard error (bp, log)",
     main = sprintf("Standard error falls as 1/sqrt(N): fitted slope %.2f", coef(lm(log(res[, 2]) ~ log(ns)))[2]))
ref <- res[1, 2] * bp * sqrt(ns[1] / ns)
lines(ns, ref, col = col["ink2"], lty = 2, lwd = 1.5)
lines(ns, res[, 2] * bp, col = col["blue"], lwd = 2)
points(ns, res[, 2] * bp, pch = 21, bg = col["blue"], col = "#fcfcfb", cex = 1.2, lwd = 1.5)
legend("topright", c("MC standard error", "slope -1/2 reference"), col = col[c("blue", "ink2")], lty = c(1, 2),
       lwd = c(2, 1.5), bty = "n", cex = 0.8, text.col = col["ink"])
dev.off()

# 4. drift bug check -----------------------------------------------------
bad <- lmm_simulate
b <- deparse(body(bad)); b <- sub("sgn \\* sweep\\(H %\\*% U", "-sgn * sweep(H %*% U", b)
body(bad) <- parse(text = b)[[1]]; environment(bad) <- asNamespace("rateslmm")
N <- 20L; Tf <- 0.25 * seq_len(N); F0 <- 0.03 + 0.0008 * seq_len(N)
z_of <- function(fun) {
  sim <- fun(F0, rep(0.25, N), Tf, Tf + 0.25, vol = rep(0.25, N), beta = 0.1, n_paths = 40000L,
             measure = "spot", antithetic = TRUE, P0_fix1 = exp(-0.03 * 0.25), seed = 3L)
  sapply(2:N, function(j) { mc <- price_caplet_mc(sim, j, F0[j]); (mc$price - price_caplet_black(sim, j, F0[j], 0.25)) / mc$se })
}
zc <- z_of(lmm_simulate); zb <- z_of(bad)
setup("04_drift_check.png")
yl <- range(c(zc, zb, -4, 4)); yl <- yl + c(-0.05, 0.05) * diff(yl)
plot(NA, xlim = range(Tf[-1]), ylim = yl, xlab = "Caplet fixing (years)", ylab = "(MC - Black) / SE",
     main = "Caplet bias test, spot measure: correct drift vs the original sign error")
rect(min(Tf), -3, max(Tf), 3, col = "#eef3fb", border = NA)
gridlines(pretty(yl)); abline(h = 0, col = col["ink2"], lwd = 1)
lines(Tf[-1], zc, col = col["blue"], lwd = 2); points(Tf[-1], zc, pch = 21, bg = col["blue"], col = "#fcfcfb", cex = 1.1)
lines(Tf[-1], zb, col = col["orange"], lwd = 2); points(Tf[-1], zb, pch = 21, bg = col["orange"], col = "#fcfcfb", cex = 1.1)
legend("bottomleft", c("Rewritten engine", "Drift sign flipped (old bug)", "+/- 3 SE band"), col = c(col[c("blue", "orange")], "#cfdcf2"),
       lty = c(1, 1, NA), pch = c(21, 21, 15), pt.bg = col[c("blue", "orange", "blue")], pt.cex = c(1, 1, 2), lwd = 2, bty = "n", cex = 0.85, text.col = col["ink"])
dev.off()

# 5. Rebonato vs MC heatmap ---------------------------------------------
rho <- build_correlation(tn$T_fix, 0.1)
E <- c(1, 2, 3, 4, 5); Tn <- c(1, 2, 3, 4, 5); n_runs <- 4L
price <- array(NA_real_, c(length(E), length(Tn), n_runs)); se2 <- price
cells <- list()
for (run in seq_len(n_runs)) {   # independent runs of 40k paths (memory-bound), then pooled
  sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vf, rho = rho, n_paths = 40000L,
                      steps_per_period = 2L, antithetic = TRUE, seed = 100L + run)
  for (r in seq_along(E)) for (s in seq_along(Tn)) {
    a <- which.min(abs(tn$T_fix - E[r])); b <- a + as.integer(Tn[s] * 4) - 1L
    if (b > length(tn$F0)) next
    leg <- lmm_fixed_leg(a, b, tn$deltas, 4L)
    mc <- price_swaption_mc(sim, a, b, lmm_swap_rate0(sim, a, b, leg$idx, leg$tau)$S0, leg$idx, leg$tau)
    price[r, s, run] <- mc$price; se2[r, s, run] <- mc$se^2
  }
  rm(sim); invisible(gc())
}
D <- matrix(NA_real_, length(E), length(Tn)); Zs <- D
for (r in seq_along(E)) for (s in seq_along(Tn)) {
  a <- which.min(abs(tn$T_fix - E[r])); b <- a + as.integer(Tn[s] * 4) - 1L
  if (b > length(tn$F0)) next
  leg <- lmm_fixed_leg(a, b, tn$deltas, 4L)
  reb <- rebonato_swaption_vol(tn, a, b, vf, rho, leg$idx, leg$tau)
  p <- mean(price[r, s, ]); se <- sqrt(sum(se2[r, s, ])) / n_runs
  mv <- implied_vol_black(p, reb$A0, reb$S0, reb$S0, tn$T_fix[a])
  vega <- reb$A0 * reb$S0 * sqrt(tn$T_fix[a]) * dnorm(0.5 * mv * sqrt(tn$T_fix[a]))
  D[r, s] <- (reb$vol - mv) * 1e4; Zs[r, s] <- se / vega * 1e4
}
png(file.path(out, "05_rebonato_vs_mc.png"), width = 1500, height = 1150, res = 200, bg = "#fcfcfb")
par(mar = c(4.4, 4.8, 3.4, 1.2), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
    fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n", tcl = 0, mgp = c(2.6, 0.5, 0))
lim <- max(abs(D), na.rm = TRUE)
ramp <- grDevices::colorRampPalette(c("#1c5cab", "#86b6ef", "#f0efec", "#f3a27f", "#b8461c"))(101)
plot(NA, xlim = c(0.5, length(Tn) + 0.5), ylim = c(length(E) + 0.5, 0.5), xaxt = "n", yaxt = "n",
     xlab = "Swap tenor (years)", ylab = "Option expiry (years)",
     main = "Rebonato minus Monte Carlo implied vol (vol bp), ATM payer swaptions")
axis(1, seq_along(Tn), Tn, lwd = 0); axis(2, seq_along(E), E, lwd = 0)
for (r in seq_along(E)) for (s in seq_along(Tn)) {
  if (is.na(D[r, s])) next
  ci <- round(50 + 50 * D[r, s] / lim) + 1
  rect(s - 0.48, r - 0.48, s + 0.48, r + 0.48, col = ramp[ci], border = "#fcfcfb", lwd = 2)
  text(s, r, sprintf("%+.1f\n(SE %.1f)", D[r, s], Zs[r, s]), cex = 0.78, col = col["ink"])
}
mtext("abcd vols calibrated to the illustrative caps, beta = 0.1, 4 x 40k antithetic paths pooled", side = 3, line = 0.3,
      cex = 0.75, col = col["ink2"])
dev.off()
cat("written:", list.files(out), "\n")

source("validation/fig_hedge.R")
source("validation/fig_cross_model.R")
source("validation/fig_risk_backtest.R")
source("validation/fig_risk_backtest_t.R")
source("validation/fig_rfr_shift.R")
source("validation/fig_scenario_pnl.R")
