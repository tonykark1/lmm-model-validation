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
     main = sprintf("Caplet vols: stripped from caps vs abcd fit (RMSE %.0f vol bp, k_i make it exact)", cal$rmse_bp))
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

# Figures 6-14 read saved study results (validation/run_studies.R, run/score_risk_backtest.R);
# each is skipped if its results file is missing.
result <- function(f) { p <- file.path("validation/results", f); if (file.exists(p)) readRDS(p) }
panels <- function(file, n = 2L, w = 2000, h = 900) {
  png(file.path(out, file), width = w, height = h, res = 200, bg = "#fcfcfb")
  par(mfrow = c(1, n), mar = c(4.2, 4.6, 3.2, 1.2), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.8, 0.6, 0))
}
key <- function(pos, labels, cols, cex = 0.7, ...) legend(pos, labels, col = cols, bty = "n", cex = cex, text.col = col["ink"], ...)

# 6. swaption delta-hedge backtest ---------------------------------------
if (!is.null(hd <- result("hedge.rds"))) {
  panels("06_hedge_pnl.png")
  tb <- hd$abcd$table; hv <- sort(unique(tb$hedge_vol)); cs <- col[c("orange", "blue", "aqua")]
  labs <- sprintf(c("hedge vol %.1f%% (3 pts low)", "hedge vol %.1f%% (HW2000)", "hedge vol %.1f%% (3 pts high)"), 100 * hv)
  n <- sort(unique(tb$n_rebal)); yl <- range(c(tb$sd_bp, hd$flat$table$sd_bp))
  plot(NA, xlim = range(n), ylim = yl, log = "xy", xlab = "Rebalances to expiry (log)",
       ylab = "Std dev of hedge P&L (bp of notional, log)", main = "Hedge error against rebalancing frequency")
  abline(h = axTicks(2), col = col["grid"])
  lines(n, tb$sd_bp[1] * sqrt(n[1] / n), col = col["ink2"], lty = 3)
  for (h in seq_along(hv)) { d <- tb[tb$hedge_vol == hv[h], ]; lines(d$n_rebal, d$sd_bp, col = cs[h], lwd = 2); points(d$n_rebal, d$sd_bp, pch = 19, col = cs[h], cex = 0.7) }
  fl <- hd$flat$table; fl <- fl[fl$hedge_vol == sort(unique(fl$hedge_vol))[2], ]
  lines(fl$n_rebal, fl$sd_bp, col = col["blue"], lwd = 2, lty = 2)
  key("bottomleft", c(labs, "flat 20% vol LMM, HW2000 hedge vol", "1 / sqrt(n) reference"), c(cs, col["blue"], col["ink2"]),
      lwd = c(2, 2, 2, 2, 1), lty = c(1, 1, 1, 2, 3))
  plot(NA, xlim = range(n), ylim = c(0, 1), log = "x", xlab = "Rebalances to expiry (log)",
       ylab = "Share of paths with a gain", main = "Mis-specified vol: the P&L sign follows the vol error")
  abline(h = seq(0, 1, 0.25), col = col["grid"])
  for (h in seq_along(hv)) { d <- tb[tb$hedge_vol == hv[h], ]; lines(d$n_rebal, d$p_gain, col = cs[h], lwd = 2); points(d$n_rebal, d$p_gain, pch = 19, col = cs[h], cex = 0.7) }
  key("bottomleft", labs, cs, lwd = 2)
  invisible(dev.off())
}

# 7. cross-model Bermudan: HW1F tree vs LMM -------------------------------
if (!is.null(cm <- result("cross_model.rds"))) {
  panels("07_cross_model_bermudan.png")
  lm_ <- cm$lmm; bd <- cm$bounds; hs <- cm$hw_sweep
  yl <- range(c(lm_$premium_bp, hs$premium_bp, cm$hw$premium_bp, lm_$premium_bp[match(bd$beta, lm_$beta)] + bd$gap_bp + 2 * bd$gap_se_bp))
  yl <- c(floor(yl[1] / 10) * 10, ceiling(yl[2] / 10) * 10)
  x <- seq_along(lm_$beta)
  plot(NA, xlim = c(0.7, length(x) + 0.3), ylim = yl, xaxt = "n", xlab = "LMM correlation decay beta (0 = one factor)",
       ylab = "Bermudan minus max European (bp)", main = "LMM: same Europeans, premium grows with decorrelation")
  axis(1, at = x, labels = lm_$beta); abline(h = pretty(yl), col = col["grid"])
  abline(h = cm$hw$premium_bp, col = col["orange"], lwd = 2, lty = 2)
  ib <- match(bd$beta, lm_$beta)
  segments(x[ib], lm_$premium_bp[ib], x[ib], lm_$premium_bp[ib] + bd$gap_bp, col = col["blue"], lwd = 6, lend = 1)
  lines(x, lm_$premium_bp, col = col["blue"], lwd = 2); points(x, lm_$premium_bp, pch = 19, col = col["blue"], cex = 0.8)
  key("topleft", c("LMM, LSM lower bound", "LMM, up to Andersen-Broadie upper bound", sprintf("HW1F calibrated (a = %.2f)", cm$hw$a)),
      col[c("blue", "blue", "orange")], cex = 0.72, lwd = c(2, 6, 2), lty = c(1, 1, 2))
  plot(NA, xlim = range(hs$a), ylim = yl, xlab = "HW1F mean reversion a (sigma refitted)",
       ylab = "Bermudan minus max European (bp)", main = "HW1F: premium grows with mean reversion")
  abline(h = pretty(yl), col = col["grid"])
  abline(h = lm_$premium_bp[lm_$beta == 0], col = col["blue"], lwd = 2, lty = 3)
  abline(h = lm_$premium_bp[lm_$beta == 0.1], col = col["blue"], lwd = 2, lty = 2)
  lines(hs$a, hs$premium_bp, col = col["orange"], lwd = 2); points(hs$a, hs$premium_bp, pch = 19, col = col["orange"], cex = 0.8)
  points(cm$hw$a, cm$hw$premium_bp, pch = 21, bg = "#fcfcfb", col = col["orange"], cex = 1.4, lwd = 2)
  key("topleft", c("HW1F (open dot: free (a, sigma) fit)", "LMM one factor", "LMM beta = 0.1"),
      col[c("orange", "blue", "blue")], cex = 0.72, lwd = 2, lty = c(1, 3, 2))
  invisible(dev.off())
}

# 8. real-data risk backtest ---------------------------------------------
if (!is.null(rb <- result("risk_backtest.rds"))) {
  rolling <- rb$rolling; sm <- rb$summary
  panels("08_risk_backtest.png")
  sel <- list(c("hist250", "sln", col[["orange"]]), c("ewma97", "sln", col[["blue"]]), c("hist250", "ln", col[["ink2"]]))
  upper <- max(14, max(rolling$count, na.rm = TRUE) + 2)
  plot(NA, xlim = range(rolling$date), ylim = c(0, upper), xaxt = "n", xlab = "",
       ylab = "Exceptions in the last 250 days", main = "10y payer, 1-day 99% VaR")
  yr <- seq(as.Date("2008-01-01"), as.Date("2026-01-01"), by = "2 years"); axis(1, yr, format(yr, "%Y"))
  rect(as.Date("2014-01-01"), -1, as.Date("2022-01-01"), upper + 1, col = "#efeeea", border = NA)
  abline(h = c(5, 10), col = col["ink2"], lty = c(3, 2), lwd = 0.8)
  text(min(rolling$date), c(5.5, 10.5), c("Yellow zone", "Red zone"), adj = 0, cex = 0.62, col = col["ink2"])
  for (s in sel) { d <- rolling[rolling$vol == s[1] & rolling$dist == s[2], ]; lines(d$date, d$count, col = s[3], lwd = 1.6) }
  key("topright", c("Shifted lognormal, 250-day", "Shifted lognormal, EWMA 0.97", "Lognormal, 250-day"),
      sapply(sel, `[`, 3), cex = 0.68, lwd = 2)
  x <- sm[sm$horizon == 1 & sm$dist == "sln" & sm$corr == "full", ]
  books <- c("pay2", "pay5", "pay10", "steep2s10s", "fly2s5s10s"); vols <- c("hist250", "hist750", "ewma97")
  cs <- col[c("orange", "aqua", "blue")]
  plot(NA, xlim = c(0.5, 5.5), ylim = c(0, max(3, 100 * max(x$rate99) * 1.3)), xaxt = "n", xlab = "",
       ylab = "1-day 99% VaR exception rate (%)", main = "Exception rate by book (target 1%)")
  axis(1, 1:5, c("2y", "5y", "10y", "2s10s", "2s5s10s fly"), cex.axis = 0.8)
  abline(h = axTicks(2), col = col["grid"]); abline(h = 1, col = col["ink2"], lty = 3)
  for (v in seq_along(vols)) for (b in seq_along(books)) {
    r <- x[x$vol == vols[v] & x$book == books[b], ]
    points(b + (v - 2) * 0.18, 100 * r$rate99, pch = 19, col = cs[v], cex = 1.1)
  }
  key("topleft", c("250-day equal weight", "750-day equal weight", "EWMA 0.97"), cs, pch = 19)
  invisible(dev.off())
}

# 9. Gaussian vs Student-t one-day forecasts -------------------------------
if (!is.null(rt <- result("risk_backtest_t.rds"))) {
  breach <- subset(rt$summary$all, horizon == 1L); scores <- subset(rt$dm, horizon == 1L)
  books <- c(pay2 = "2y payer", pay5 = "5y payer", pay10 = "10y payer", steep2s10s = "2s10s", fly2s5s10s = "2s5s10s fly")
  shocks <- c(gauss = "Gaussian", t5 = "Student-t (5 df)", t_est = "Student-t (fitted df)")
  colours <- setNames(col[c("ink2", "orange", "blue")], names(shocks))
  symbols <- c(gauss = 19L, t5 = 17L, t_est = 15L); offsets <- c(gauss = -0.18, t5 = 0, t_est = 0.18)
  variants <- unique(breach[c("vol", "dist")]); variants <- variants[order(variants$vol, variants$dist), ]
  vol_names <- c(ewma97 = "EWMA 0.97", hist250 = "250-day"); dist_names <- c(n = "normal forwards", sln = "shifted lognormal")
  breach_ylim <- c(0, 100 * max(breach$rate99) * 1.1); score_ylim <- extendrange(c(0, scores$dm_mean), f = 0.07)
  png(file.path(out, "09_risk_backtest_t.png"), width = 2100, height = 1900, res = 200, bg = "#fcfcfb")
  layout(rbind(c(1L, 1L), matrix(2:9, 4L, 2L, byrow = TRUE)), heights = c(0.7, rep(2.2, 4L)))
  par(mar = rep(0, 4)); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0.5, 0.72, "One-day tail forecasts by swap book", cex = 1.32, col = col["ink"])
  legend(0.5, 0.24, unname(shocks), horiz = TRUE, xjust = 0.5, yjust = 0.5, col = colours, pch = symbols, bty = "n", cex = 0.85)
  par(mar = c(2.6, 4.3, 1.6, 0.7), mgp = c(2.35, 0.5, 0), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      las = 1, bty = "n", tcl = -0.25, cex.axis = 0.83, cex.main = 0.88)
  for (i in seq_len(nrow(variants))) {
    v <- variants[i, ]; label <- paste(vol_names[[v$vol]], dist_names[[v$dist]], sep = " / ")
    for (is_breach in c(TRUE, FALSE)) {
      data <- if (is_breach) breach else scores
      d <- data[data$vol == v$vol & data$dist == v$dist, ]
      plot(NA, xlim = c(0.55, length(books) + 0.45), ylim = if (is_breach) breach_ylim else score_ylim, xaxt = "n",
           xlab = "", ylab = if (is_breach) "99% VaR breaches (%)" else "FZ0: t minus Gaussian", main = label)
      abline(h = axTicks(2), col = col["grid"]); abline(h = if (is_breach) 1 else 0, lty = 2L, col = col["ink2"])
      axis(1, seq_along(books), unname(books), cex.axis = 0.76)
      points(match(d$book, names(books)) + offsets[d$shock], if (is_breach) 100 * d$rate99 else d$dm_mean,
             col = colours[d$shock], pch = symbols[d$shock], cex = 1.05)
    }
  }
  invisible(dev.off())
}

# 10. ESTR and the forward market model; 11. negative rates with a shifted LMM
if (!is.null(r <- result("rfr_shift.rds"))) {
  panels("10_rfr_estr.png")
  e <- r$estr; p <- r$periods; yl <- range(100 * c(e$estr, p$realized))
  plot(e$date, 100 * e$estr, type = "n", ylim = yl, xlab = "", ylab = "Rate (%)", main = "ESTR and its 3-month compounded rate")
  abline(h = axTicks(2), col = col["grid"]); abline(h = 0, col = col["ink2"], lty = 3)
  lines(e$date, 100 * e$estr, col = col["ink2"], lwd = 1)
  lines(p$end, 100 * p$realized, col = col["blue"], lwd = 1.8, type = "s")   # plotted at payment
  key("bottomright", c("Daily ESTR", "3m compounded in arrears (at payment)"), col[c("ink2", "blue")], lwd = c(1, 1.8))
  d <- r$decay
  plot(d$fraction, d$ratio, type = "n", ylim = c(0, 1), xlab = "Share of the accrual period elapsed",
       ylab = "Remaining error SD / SD at the start", main = sprintf("What is still unknown (%d periods)", r$n_periods))
  abline(h = axTicks(2), col = col["grid"])
  lines(d$fraction, d$no_decay, col = col["ink2"], lwd = 1.4, lty = 2)
  lines(d$fraction, d$fmm_linear, col = col["orange"], lwd = 1.8)
  points(d$fraction, d$ratio, pch = 19, col = col["blue"], cex = 1.1)
  key("topright", c("Real ESTR", "Forward market model, linear decay: (1-f)^1.5", "Vol kept to payment: (1-f)^0.5"),
      col[c("blue", "orange", "ink2")], cex = 0.68, pch = c(19, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 1.8, 1.4))
  invisible(dev.off())

  panels("11_negative_rates.png")
  Tq <- 0.25 * seq_along(r$F_neg) - 0.125
  plot(Tq, 1e4 * r$F_neg, type = "n", ylim = c(min(1e4 * r$F_neg) - 20, 10), xlab = "Years",
       ylab = "3-month forward (bp)", main = sprintf("ECB AAA curve on %s", format(r$neg_date, "%d %b %Y")))
  abline(h = axTicks(2), col = col["grid"]); abline(h = 0, col = col["ink2"], lty = 3)
  lines(Tq, 1e4 * r$F_neg, col = col["blue"], lwd = 1.8); points(Tq, 1e4 * r$F_neg, pch = 19, cex = 0.6, col = col["blue"])
  s <- r$smile; sh <- sort(unique(s$shift)); cs <- col[c("orange", "aqua", "blue", "ink2")]
  plot(NA, xlim = range(s$K_bp), ylim = range(s$normal_vol_bp) + c(-2, 2), xlab = "Strike (bp)",
       ylab = "Normal implied vol (bp)", main = "5y caplet: same ATM vol, different shift")
  abline(h = axTicks(2), col = col["grid"])
  for (k in seq_along(sh)) { x <- s[s$shift == sh[k], ]; lines(x$K_bp, x$normal_vol_bp, col = cs[k], lwd = 1.8) }
  key("top", sprintf("Shift %g%%", 100 * sh), cs, lwd = 1.8, ncol = 2)
  invisible(dev.off())
}

# 12. swaption P&L under curve scenarios: full revaluation vs delta estimate (package only)
bumps <- seq(-100, 100, by = 10)
sc <- scenario_pnl_swaption(disc, val, "2Y", "5Y", vol = 0.25, bumps_bp = bumps)
d1 <- scenario_pnl_swaption(disc, val, "2Y", "5Y", vol = 0.25, bumps_bp = c(-1, 1))   # 1 bp sensitivity per shape
panels("12_scenario_pnl.png", n = 3L, w = 2200, h = 820)
par(mar = c(4.2, 4.6, 3, 1), oma = c(0, 0, 1.6, 0), cex.main = 1)
yl <- range(1e4 * sc$pnl) * 1.08
for (sh in c("parallel", "twist", "butterfly")) {
  x <- sc[sc$shape == sh, ]; s1 <- d1[d1$shape == sh, ]; dv01 <- (s1$pnl[2] - s1$pnl[1]) / 2
  plot(x$bump_bp, 1e4 * x$pnl, type = "n", ylim = yl, xlab = "Curve shock (bp)", ylab = if (sh == "parallel") "P&L (bp of notional)" else "",
       main = c(parallel = "Parallel", twist = "Twist (0 short end, +shock long end)", butterfly = "Butterfly (hump at 10y)")[[sh]])
  abline(h = axTicks(2), col = col["grid"]); abline(h = 0, v = 0, col = col["ink2"], lty = 3)
  lines(x$bump_bp, 1e4 * dv01 * x$bump_bp, col = col["orange"], lwd = 1.6, lty = 2)
  lines(x$bump_bp, 1e4 * x$pnl, col = col["blue"], lwd = 2.2)
  if (sh == "parallel") key("topleft", c("Full revaluation", "Delta estimate (1 bp DV01 x shock)", "Old function: always 0"),
                            col[c("blue", "orange", "ink2")], cex = 0.8, lwd = c(2.2, 1.6, 1), lty = c(1, 2, 3))
}
mtext(sprintf("2y x 5y ATM payer swaption, 25%% Black vol, example OIS curve: base price %.0f bp. Strike, expiry and vol fixed",
              1e4 * (sc$price[1] - sc$pnl[1])), outer = TRUE, cex = 0.72, col = col["ink2"], line = 0.2)
invisible(dev.off())
# 13. recalibrating the Gaussian forecasts from past errors (score_risk_backtest.R recal)
if (!is.null(rc <- result("risk_recalibration.rds"))) {
  panels("13_risk_recalibration.png")
  s <- subset(rc$summary$all, horizon == 1L & method %in% c("raw", "scale", "conformal"))
  ms <- c(raw = "Model as is", scale = "Width rescaled", conformal = "Conformal 99%")
  cs <- col[c("ink2", "blue", "orange")]; n <- s$n[1]
  ok <- vapply(0:(3 * n %/% 100), function(k) backtest_kupiec(seq_len(n) <= k, 0.01)[["p_value"]] >= 0.05, TRUE)
  band <- 100 * range(which(ok) - 1L) / n
  plot(NA, xlim = c(0.5, 3.5), ylim = c(0, max(3, 100 * max(s$rate99) * 1.05)), xaxt = "n", xlab = "",
       ylab = "1-day 99% VaR breach rate (%)", main = sprintf("%d variant-book forecasts, %d days", nrow(s) / 3, n))
  rect(0.5, band[1], 3.5, band[2], col = "#efeeea", border = NA)
  abline(h = axTicks(2), col = col["grid"]); abline(h = 1, col = col["ink2"], lty = 3)
  axis(1, 1:3, sprintf("%s\n%d/%d rejected", ms, sapply(names(ms), function(m) sum(s$kupiec_p[s$method == m] < 0.05)),
                       nrow(s) / 3), cex.axis = 0.72, padj = 0.6)
  set.seed(1)
  for (i in seq_along(ms)) { r <- s$rate99[s$method == names(ms)[i]]
    points(i + runif(length(r), -0.22, 0.22), 100 * r, pch = 19, cex = 0.6, col = adjustcolor(cs[i], 0.75)) }
  text(3.45, band[1], "Kupiec does not reject", adj = c(1, 1.4), cex = 0.62, col = col["ink2"])
  f <- rc$factors
  plot(NA, xlim = range(f$date), ylim = c(min(0.75, f$scale, f$conformal), 1.1 * max(f$scale, f$conformal)), xaxt = "n", xlab = "",
       ylab = "Multiplier on the model's 99% VaR", main = "10y payer, 250-day shifted lognormal")
  yr <- seq(as.Date("2010-01-01"), as.Date("2026-01-01"), by = "2 years"); axis(1, yr, format(yr, "%Y"))
  rect(as.Date("2014-01-01"), 0, as.Date("2022-01-01"), 2, col = "#efeeea", border = NA)
  abline(h = 1, col = col["ink2"], lty = 3)
  lines(f$date, f$scale, col = col["blue"], lwd = 1.6); lines(f$date, f$conformal, col = col["orange"], lwd = 1.6)
  key("topleft", c("Width rescaled (RMS of P&L / model sd)", "Conformal 99% (past loss / VaR)"), col[c("blue", "orange")], lwd = 2)
  invisible(dev.off())
}
# 14. Bermudan price under ECB-estimated correlation structures (run_studies.R corr_risk)
if (!is.null(cr <- result("corr_model_risk.rds")) && !is.null(cm <- result("cross_model.rds"))) {
  panels("14_corr_model_risk.png")
  r <- cr$rows; st <- c(one = "1 factor", pca2 = "PCA 2", pca3 = "PCA 3", exp = "Exponential", full = "Full")
  gr <- unique(r[c("date", "window")]); cs <- col[c("orange", "blue", "aqua", "ink2")]; dts <- sort(unique(r$date))
  yl <- range(r$berm_bp) + c(-0.6, 0.6)
  plot(NA, xlim = c(0.6, 5.4), ylim = yl, xaxt = "n", xlab = "", ylab = "Bermudan price (bp)",
       main = "Same Europeans, correlation estimated from ECB data")
  axis(1, 1:5, unname(st), cex.axis = 0.8); abline(h = pretty(yl), col = col["grid"])
  for (g in seq_len(nrow(gr))) {
    d <- r[r$date == gr$date[g] & r$window == gr$window[g], ]; d <- d[match(names(st), d$structure), ]
    k <- match(gr$date[g], dts); lt <- if (gr$window[g] == 250L) 1 else 2
    lines(1:5, d$berm_bp, col = adjustcolor(cs[k], 0.6), lty = lt); points(1:5, d$berm_bp, pch = 19, cex = 0.7, col = cs[k])
  }
  key("bottomright", c(format(dts, "%Y"), "250-day window", "750-day window"), c(cs, col["ink2"], col["ink2"]),
      lwd = c(rep(NA, 4), 1, 1), lty = c(rep(NA, 4), 1, 2), pch = c(rep(19, 4), NA, NA), cex = 0.66)
  lm_ <- cm$lmm; ex <- r[r$structure == "exp", ]
  plot(lm_$beta, lm_$berm_bp, log = "x", type = "n", xlim = c(0.015, 1), ylim = range(c(lm_$berm_bp, r$berm_bp)),
       xlab = "Exponential correlation decay beta (log)", ylab = "Bermudan price (bp)", main = "Where the data sit on the synthetic sweep")
  abline(h = pretty(range(lm_$berm_bp)), col = col["grid"])
  rect(min(ex$beta), -1e3, max(ex$beta), 1e3, col = "#efeeea", border = NA)
  ok <- lm_$beta > 0
  lines(lm_$beta[ok], lm_$berm_bp[ok], col = col["blue"], lwd = 2); points(lm_$beta[ok], lm_$berm_bp[ok], pch = 19, col = col["blue"], cex = 0.8)
  abline(h = lm_$berm_bp[lm_$beta == 0], col = col["ink2"], lty = 3)
  points(ex$beta, ex$berm_bp, pch = 21, bg = "#fcfcfb", col = col["orange"], lwd = 1.6)
  key("topleft", c("Synthetic sweep (section 9)", "Fitted to ECB data", "One factor", "Range of fitted beta"),
      c(col[c("blue", "orange", "ink2")], "#efeeea"), lwd = c(2, NA, 1, NA), lty = c(1, NA, 3, NA), pch = c(19, 21, NA, 15),
      pt.cex = c(0.8, 1, NA, 2), cex = 0.7)
  invisible(dev.off())
}
cat("written:", list.files(out), "\n")
