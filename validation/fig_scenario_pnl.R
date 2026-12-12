# 12. Swaption P&L under curve scenarios: full revaluation vs first-order (delta) estimate.
# Sourced by make_figures.R; can also run alone. Needs only the package.
suppressMessages(library(rateslmm))
if (!exists("out") || !exists("col", inherits = FALSE)) {
  out <- "docs/figures"
  col <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
}
ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm")); ois$rate <- as.numeric(ois$rate)
vd <- as.Date("2025-01-02")
disc <- ois_bootstrap(ois, valuation_date = vd, fixed_leg_freq = "1M", fixed_leg_dcc = "ACT/360", spot_lag = 2L)
bumps <- seq(-100, 100, by = 10)
sc <- scenario_pnl_swaption(disc, vd, "2Y", "5Y", vol = 0.25, bumps_bp = bumps)
d1 <- scenario_pnl_swaption(disc, vd, "2Y", "5Y", vol = 0.25, bumps_bp = c(-1, 1))   # 1 bp sensitivity per shape
base <- sc$price[1] - sc$pnl[1]

png(file.path(out, "12_scenario_pnl.png"), width = 2200, height = 820, res = 200, bg = "#fcfcfb")
par(mfrow = c(1, 3), mar = c(4.2, 4.6, 3, 1), oma = c(0, 0, 1.6, 0), col.axis = col["ink2"], col.lab = col["ink"],
    col.main = col["ink"], fg = col["ink2"], las = 1, cex.main = 1, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.8, 0.6, 0))
yl <- range(1e4 * sc$pnl) * 1.08
for (sh in c("parallel", "twist", "butterfly")) {
  x <- sc[sc$shape == sh, ]; s1 <- d1[d1$shape == sh, ]; dv01 <- (s1$pnl[2] - s1$pnl[1]) / 2
  plot(x$bump_bp, 1e4 * x$pnl, type = "n", ylim = yl, xlab = "Curve shock (bp)", ylab = if (sh == "parallel") "P&L (bp of notional)" else "",
       main = c(parallel = "Parallel", twist = "Twist (0 short end, +shock long end)", butterfly = "Butterfly (hump at 10y)")[[sh]])
  abline(h = axTicks(2), col = col["grid"]); abline(h = 0, v = 0, col = col["ink2"], lty = 3)
  lines(x$bump_bp, 1e4 * dv01 * x$bump_bp, col = col["orange"], lwd = 1.6, lty = 2)
  lines(x$bump_bp, 1e4 * x$pnl, col = col["blue"], lwd = 2.2)
  if (sh == "parallel") legend("topleft", c("Full revaluation", "Delta estimate (1 bp DV01 x shock)", "Old function: always 0"),
                               col = col[c("blue", "orange", "ink2")], lwd = c(2.2, 1.6, 1), lty = c(1, 2, 3), bty = "n", cex = 0.8, text.col = col["ink"])
}
mtext(sprintf("2y x 5y ATM payer swaption, 25%% Black vol, example OIS curve: base price %.0f bp; strike, expiry and vol fixed", 1e4 * base),
      outer = TRUE, cex = 0.72, col = col["ink2"], line = 0.2)
invisible(dev.off())
