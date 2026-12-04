# 10. ESTR and the forward market model; 11. negative rates with a shifted LMM
# (needs validation/results/rfr_shift.rds). Sourced by make_figures.R; can also run alone.
if (!exists("out") || !exists("col", inherits = FALSE)) {
  out <- "docs/figures"
  col <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
}
rf <- "validation/results/rfr_shift.rds"
if (file.exists(rf)) {
  r <- readRDS(rf)
  style <- function() par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3.2, 1.2), col.axis = col["ink2"], col.lab = col["ink"],
                          col.main = col["ink"], fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n",
                          tcl = -0.25, mgp = c(2.8, 0.6, 0))

  png(file.path(out, "10_rfr_estr.png"), width = 2000, height = 900, res = 200, bg = "#fcfcfb"); style()
  # left: daily ESTR and the realized 3-month compounded rate, plotted at the end of its period
  e <- r$estr; p <- r$periods
  yl <- range(100 * c(e$estr, p$realized))
  plot(e$date, 100 * e$estr, type = "n", ylim = yl, xlab = "", ylab = "Rate (%)", main = "ESTR and its 3-month compounded rate")
  abline(h = axTicks(2), col = col["grid"]); abline(h = 0, col = col["ink2"], lty = 3)
  lines(e$date, 100 * e$estr, col = col["ink2"], lwd = 1)
  lines(p$end, 100 * p$realized, col = col["blue"], lwd = 1.8, type = "s")
  legend("bottomright", c("Daily ESTR", "3m compounded in arrears (at payment)"), col = col[c("ink2", "blue")],
         lwd = c(1, 1.8), bty = "n", cex = 0.7, text.col = col["ink"])
  # right: unknown part of the rate vs elapsed share of the period
  d <- r$decay
  plot(d$fraction, d$ratio, type = "n", ylim = c(0, 1), xlab = "Share of the accrual period elapsed",
       ylab = "Remaining error SD / SD at the start", main = sprintf("What is still unknown (%d periods)", r$n_periods))
  abline(h = axTicks(2), col = col["grid"])
  lines(d$fraction, d$no_decay, col = col["ink2"], lwd = 1.4, lty = 2)
  lines(d$fraction, d$fmm_linear, col = col["orange"], lwd = 1.8)
  points(d$fraction, d$ratio, pch = 19, col = col["blue"], cex = 1.1)
  legend("topright", c("Real ESTR", "Forward market model, linear decay: (1-f)^1.5", "Vol kept to payment: (1-f)^0.5"),
         col = col[c("blue", "orange", "ink2")], pch = c(19, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 1.8, 1.4),
         bty = "n", cex = 0.68, text.col = col["ink"])
  invisible(dev.off())

  png(file.path(out, "11_negative_rates.png"), width = 2000, height = 900, res = 200, bg = "#fcfcfb"); style()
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
  legend("top", sprintf("Shift %g%%", 100 * sh), col = cs, lwd = 1.8, bty = "n", cex = 0.7, text.col = col["ink"], ncol = 2)
  invisible(dev.off())
}
