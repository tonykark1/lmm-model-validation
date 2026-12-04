# 8. real-data risk backtest (needs validation/results/risk_backtest.rds)
# Sourced by make_figures.R (uses its col / out helpers); can also run on its own.
if (!exists("out") || !exists("col", inherits = FALSE)) {
  out <- "docs/figures"
  col <- c(blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
}
rf <- "validation/results/risk_backtest.rds"
if (file.exists(rf)) {
  result <- readRDS(rf)
  rolling <- result$rolling
  sm <- result$summary
  png(file.path(out, "08_risk_backtest.png"), width = 2000, height = 900, res = 200, bg = "#fcfcfb")
  par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3.2, 1.2), col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      fg = col["ink2"], las = 1, cex.main = 0.95, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.8, 0.6, 0))
  # left: rolling 250-day count of 99% VaR exceptions, 10y payer, 1-day, full correlation
  sel <- list(c("hist250", "sln", col[["orange"]]), c("ewma97", "sln", col[["blue"]]), c("hist250", "ln", col[["ink2"]]))
  upper <- max(14, max(rolling$count, na.rm = TRUE) + 2)
  plot(NA, xlim = range(rolling$date), ylim = c(0, upper), xaxt = "n", xlab = "",
       ylab = "Exceptions in the last 250 days", main = "10y payer, 1-day 99% VaR")
  yr <- seq(as.Date("2008-01-01"), as.Date("2026-01-01"), by = "2 years")
  axis(1, yr, format(yr, "%Y"))
  rect(as.Date("2014-01-01"), -1, as.Date("2022-01-01"), upper + 1, col = "#efeeea", border = NA)
  abline(h = c(5, 10), col = col["ink2"], lty = c(3, 2), lwd = 0.8)
  text(min(rolling$date), c(5.5, 10.5), c("Yellow zone", "Red zone"), adj = 0,
       cex = 0.62, col = col["ink2"])
  for (s in sel) {
    d <- rolling[rolling$vol == s[1] & rolling$dist == s[2], ]
    lines(d$date, d$count, col = s[3], lwd = 1.6)
  }
  legend("topright", c("Shifted lognormal, 250-day", "Shifted lognormal, EWMA 0.97", "Lognormal, 250-day"),
         col = sapply(sel, `[`, 3), lwd = 2, bty = "n", cex = 0.68, text.col = col["ink"])
  # right: exception rate by book and vol estimator (shifted lognormal, full correlation)
  x <- sm[sm$horizon == 1 & sm$dist == "sln" & sm$corr == "full", ]
  books <- c("pay2", "pay5", "pay10", "steep2s10s", "fly2s5s10s"); vols <- c("hist250", "hist750", "ewma97")
  cs <- col[c("orange", "aqua", "blue")]
  plot(NA, xlim = c(0.5, 5.5), ylim = c(0, max(3, 100 * max(x$rate99) * 1.3)), xaxt = "n", xlab = "",
       ylab = "1-day 99% VaR exception rate (%)", main = "Exception rate by book (target 1%)")
  axis(1, 1:5, c("2y", "5y", "10y", "2s10s", "2s5s10s fly"), cex.axis = 0.8)
  abline(h = axTicks(2), col = col["grid"])
  abline(h = 1, col = col["ink2"], lty = 3)
  for (v in seq_along(vols)) for (b in seq_along(books)) {
    r <- x[x$vol == vols[v] & x$book == books[b], ]
    points(b + (v - 2) * 0.18, 100 * r$rate99, pch = 19, col = cs[v], cex = 1.1)
  }
  legend("topleft", c("250-day equal weight", "750-day equal weight", "EWMA 0.97"), col = cs, pch = 19, bty = "n", cex = 0.7, text.col = col["ink"])
  invisible(dev.off())
}
