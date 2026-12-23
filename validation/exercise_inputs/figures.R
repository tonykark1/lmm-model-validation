# Two figures from the saved results. Run from the repository root:
#   Rscript validation/exercise_inputs/figures.R
dir <- "validation/exercise_inputs"
col <- c(blue = "#2a78d6", orange = "#eb6834", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
m <- read.csv(file.path(dir, "matched_inputs.csv"))
b <- subset(read.csv(file.path(dir, "bounds.csv")), inner == 1024)
g <- subset(read.csv("validation/grid.csv"), model == "LMM")
open_png <- function(file, h) {
  png(file.path("docs/figures", file), width = 1600, height = h, res = 200, bg = "#fcfcfb")
  par(col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"], fg = col["ink2"],
      las = 1, font.main = 1, bty = "n", tcl = -0.25, mgp = c(2.6, 0.6, 0))
}

# 15: same inputs, regression vs network, central strike
open_png("15_exercise_inputs.png", 1500)
par(mar = c(6.2, 10.2, 4.6, 1.6))
d <- subset(m, strike_shift_bp == 0); d <- d[order(d$beta), ]
rows <- c("poly_ends", "deep_ends", "poly_full", "deep_full")
labs <- c("Regression, 2 rates", "Neural net, 2 rates", "Regression, full curve", "Neural net, full curve")
y0 <- c(12, 6, 0)
plot(NA, xlim = c(-1, 9), ylim = c(-0.6, 16.4), axes = FALSE, xlab = "", ylab = "")
axis(1, seq(0, 8, 2), lwd = 0)
for (s in 1:3) {
  y <- y0[s] + 3:0
  segments(seq(0, 8, 2), y0[s] - 0.5, seq(0, 8, 2), y0[s] + 3.5, col = col[c("ink2", rep("grid", 4))])
  v <- unlist(d[s, paste0(rows, "_gain_bp")]); se <- unlist(d[s, paste0(rows, "_gain_se")])
  rect(pmin(0, v), y - 0.33, pmax(0, v), y + 0.33, border = NA, col = col[c("blue", "orange")])
  segments(v - 1.96 * se, y, v + 1.96 * se, y, col = col["ink"], lwd = 1.5)
  text(pmax(0, v) + 0.12, y, sprintf("%+.2f", v), adj = 0, cex = 0.85, col = col["ink"])
  mtext(labs, 2, at = y, line = 0.4, cex = 0.82, col = col["ink"])
  text(-3.55, y0[s] + 3.9, c("Low correlation decay (0.02)", "Medium decay (0.1), base case", "High decay (1.0), stress case")[s],
       adj = 0, font = 2, cex = 0.9, col = col["ink"], xpd = NA)
}
mtext("With the right inputs, regression rivals the neural net", 3, line = 2.6, adj = 0, at = -3.55, cex = 1.2, col = col["ink"])
mtext("Extra Bermudan value over a cubic regression that sees only the swap rate (bp)", 3, line = 1.1, adj = 0,
      at = -3.55, cex = 0.85, col = col["ink2"])
mtext(paste0("5y Bermudan payer swaption, synthetic market, at-the-money strike. About 500 batches per case, each scored on\n",
             "24,000 fresh paths. \"2 rates\" = first and last remaining forward rate. All rules also see the swap rate."),
      1, line = 4.4, adj = 0, at = -3.55, cex = 0.7, col = col["ink2"])
invisible(dev.off())

# 16: same Europeans, different Bermudans
open_png("16_same_europeans.png", 1350)
par(mar = c(7.4, 4.4, 4.6, 1.4))
stopifnot(all(g$error < 2), nrow(g) == 7)
x <- match(g$parameter, sort(g$parameter))
plot(NA, xlim = c(0.7, 8), ylim = c(145, 179), axes = FALSE, xlab = "", ylab = "Bermudan price (bp of notional)")
abline(h = seq(145, 175, 5), col = col["grid"]); axis(2, seq(145, 175, 5), lwd = 0)
axis(1, x, g$parameter, lwd = 0)
title(xlab = "LMM correlation decay (0 = all rates move together)", line = 2.4)
lines(x, g$price, col = col["blue"], lwd = 2)
segments(x, g$price - 1.96 * g$se, x, g$price + 1.96 * g$se, col = col["blue"], lwd = 1.5)
points(x, g$price, pch = 19, col = col["blue"], cex = 1.1)
n <- subset(b, policy == "neural"); xn <- match(n$beta, sort(g$parameter)) + 0.14
rect(xn - 0.07, n$lower_bp, xn + 0.07, n$upper_bp, col = col["orange"], border = col["orange"], lwd = 2)
text(7.3, 173.15, "172.8\nto 173.5", adj = 0, cex = 0.85, col = col["ink"])
text(7.2, 164.06, "164.1", adj = 0, cex = 0.85, col = col["ink"])
legend("topleft", c("Standard rule (cubic, sees the swap rate only)", "Neural rule with the full curve, up to its upper bound"),
       col = col[c("blue", "orange")], lwd = c(2, 7), pch = c(19, NA), bty = "n", cex = 0.8, text.col = col["ink"], inset = c(0, -0.01))
mtext("Same European prices, very different Bermudan prices", 3, line = 2.6, adj = 0, at = 0.1, cex = 1.25, col = col["ink"])
mtext("Seven model settings that all match four European swaptions within 2 bp", 3, line = 1.1, adj = 0, at = 0.1,
      cex = 0.85, col = col["ink2"])
mtext(paste0("Synthetic market, 5y annual Bermudan payer. Blue bars: 95% Monte Carlo interval. The neural rule was run at three settings.\n",
             "Decay 1.0 is a stress case: rates one year apart correlate only 0.37."),
      1, line = 5.6, adj = 0, at = 0.1, cex = 0.7, col = col["ink2"])
invisible(dev.off())
