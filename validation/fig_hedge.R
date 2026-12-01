# 6. swaption delta-hedge backtest (needs validation/results/hedge.rds from run_hedge.R)
# Sourced by make_figures.R (uses its col / out helpers); can also run on its own.
if (!exists("out") || !is.character(col)) {
  out <- "docs/figures"
  col <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
}
hf <- "validation/results/hedge.rds"
if (file.exists(hf)) {
  hd <- readRDS(hf)
  png(file.path(out, "06_hedge_pnl.png"), width = 2000, height = 900, res = 200, bg = "#fcfcfb")
  par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3.2, 1.2), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.8, 0.6, 0))
  tb <- hd$abcd$table; hv <- sort(unique(tb$hedge_vol)); cs <- col[c("orange", "blue", "aqua")]
  labs <- sprintf(c("hedge vol %.1f%% (3 pts low)", "hedge vol %.1f%% (HW2000)", "hedge vol %.1f%% (3 pts high)"), 100 * hv)
  # left: spread of the hedge P&L against rebalances (log-log)
  n <- sort(unique(tb$n_rebal)); yl <- range(c(tb$sd_bp, hd$flat$table$sd_bp))
  plot(NA, xlim = range(n), ylim = yl, log = "xy", xlab = "Rebalances to expiry (log)",
       ylab = "Std dev of hedge P&L (bp of notional, log)", main = "Hedge error against rebalancing frequency")
  abline(h = axTicks(2), col = col["grid"])
  lines(n, tb$sd_bp[1] * sqrt(n[1] / n), col = col["ink2"], lty = 3)
  for (h in seq_along(hv)) { d <- tb[tb$hedge_vol == hv[h], ]; lines(d$n_rebal, d$sd_bp, col = cs[h], lwd = 2); points(d$n_rebal, d$sd_bp, pch = 19, col = cs[h], cex = 0.7) }
  fl <- hd$flat$table; fl <- fl[fl$hedge_vol == sort(unique(fl$hedge_vol))[2], ]
  lines(fl$n_rebal, fl$sd_bp, col = col["blue"], lwd = 2, lty = 2)
  legend("bottomleft", c(labs, "flat 20% vol LMM, HW2000 hedge vol", "1 / sqrt(n) reference"),
         col = c(cs, col["blue"], col["ink2"]), lwd = c(2, 2, 2, 2, 1), lty = c(1, 1, 1, 2, 3), bty = "n", cex = 0.7, text.col = col["ink"])
  # right: share of paths that end with a gain
  plot(NA, xlim = range(n), ylim = c(0, 1), log = "x", xlab = "Rebalances to expiry (log)",
       ylab = "Share of paths with a gain", main = "Mis-specified vol: the P&L sign follows the vol error")
  abline(h = seq(0, 1, 0.25), col = col["grid"])
  for (h in seq_along(hv)) { d <- tb[tb$hedge_vol == hv[h], ]; lines(d$n_rebal, d$p_gain, col = cs[h], lwd = 2); points(d$n_rebal, d$p_gain, pch = 19, col = cs[h], cex = 0.7) }
  legend("bottomleft", labs, col = cs, lwd = 2, bty = "n", cex = 0.7, text.col = col["ink"])
  invisible(dev.off())
}
