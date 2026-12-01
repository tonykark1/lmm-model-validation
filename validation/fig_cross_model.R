# 7. cross-model Bermudan (needs validation/results/cross_model.rds from run_cross_model.R)
if (!exists("out") || !is.character(col)) {
  out <- "docs/figures"
  col <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
}
cf <- "validation/results/cross_model.rds"
if (file.exists(cf)) {
  cm <- readRDS(cf)
  png(file.path(out, "07_cross_model_bermudan.png"), width = 2000, height = 900, res = 200, bg = "#fcfcfb")
  par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3.2, 1.2), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.8, 0.6, 0))
  lm_ <- cm$lmm; bd <- cm$bounds; hs <- cm$hw_sweep
  yl <- range(c(lm_$premium_bp, hs$premium_bp, cm$hw$premium_bp, lm_$premium_bp[match(bd$beta, lm_$beta)] + bd$gap_bp + 2 * bd$gap_se_bp))
  yl <- c(floor(yl[1] / 10) * 10, ceiling(yl[2] / 10) * 10)
  # left: LMM premium against correlation decay
  x <- seq_along(lm_$beta)
  plot(NA, xlim = c(0.7, length(x) + 0.3), ylim = yl, xaxt = "n", xlab = "LMM correlation decay beta (0 = one factor)",
       ylab = "Bermudan minus max European (bp)", main = "LMM: same Europeans, premium grows with decorrelation")
  axis(1, at = x, labels = lm_$beta); abline(h = pretty(yl), col = col["grid"])
  abline(h = cm$hw$premium_bp, col = col["orange"], lwd = 2, lty = 2)
  ib <- match(bd$beta, lm_$beta)
  segments(x[ib], lm_$premium_bp[ib], x[ib], lm_$premium_bp[ib] + bd$gap_bp, col = col["blue"], lwd = 6, lend = 1)
  lines(x, lm_$premium_bp, col = col["blue"], lwd = 2); points(x, lm_$premium_bp, pch = 19, col = col["blue"], cex = 0.8)
  legend("topleft", c("LMM, LSM lower bound", "LMM, up to Andersen-Broadie upper bound", sprintf("HW1F calibrated (a = %.2f)", cm$hw$a)),
         col = col[c("blue", "blue", "orange")], lwd = c(2, 6, 2), lty = c(1, 1, 2), bty = "n", cex = 0.72, text.col = col["ink"])
  # right: HW1F premium against mean reversion
  plot(NA, xlim = range(hs$a), ylim = yl, xlab = "HW1F mean reversion a (sigma refitted)",
       ylab = "Bermudan minus max European (bp)", main = "HW1F: premium grows with mean reversion")
  abline(h = pretty(yl), col = col["grid"])
  abline(h = lm_$premium_bp[lm_$beta == 0], col = col["blue"], lwd = 2, lty = 3)
  abline(h = lm_$premium_bp[lm_$beta == 0.1], col = col["blue"], lwd = 2, lty = 2)
  lines(hs$a, hs$premium_bp, col = col["orange"], lwd = 2); points(hs$a, hs$premium_bp, pch = 19, col = col["orange"], cex = 0.8)
  points(cm$hw$a, cm$hw$premium_bp, pch = 21, bg = "#fcfcfb", col = col["orange"], cex = 1.4, lwd = 2)
  legend("topleft", c("HW1F (open dot: free (a, sigma) fit)", "LMM one factor", "LMM beta = 0.1"),
         col = col[c("orange", "blue", "blue")], lwd = 2, lty = c(1, 3, 2), bty = "n", cex = 0.72, text.col = col["ink"])
  invisible(dev.off())
}
