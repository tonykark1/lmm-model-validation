# 9. Gaussian vs Student-t risk forecasts (1-day horizon).
# Sourced by make_figures.R; also runs on its own from the repository root.
risk_t_figure <- function(result, out, col) {
  breach <- subset(result$summary$all, horizon == 1L)
  scores <- subset(result$dm, horizon == 1L)
  books <- c(pay2 = "2y payer", pay5 = "5y payer", pay10 = "10y payer",
             steep2s10s = "2s10s", fly2s5s10s = "2s5s10s fly")
  shocks <- c(gauss = "Gaussian", t5 = "Student-t (5 df)", t_est = "Student-t (fitted df)")
  colours <- setNames(col[c("ink2", "orange", "blue")], names(shocks))
  symbols <- c(gauss = 19L, t5 = 17L, t_est = 15L)
  offsets <- c(gauss = -0.18, t5 = 0, t_est = 0.18)
  variants <- unique(breach[c("vol", "dist")])
  variants <- variants[order(variants$vol, variants$dist), ]
  vol_names <- c(ewma97 = "EWMA 0.97", hist250 = "250-day")
  dist_names <- c(n = "normal forwards", sln = "shifted lognormal")
  breach_ylim <- c(0, 100 * max(breach$rate99) * 1.1)
  score_ylim <- extendrange(c(0, scores$dm_mean), f = 0.07)

  png(file.path(out, "09_risk_backtest_t.png"), width = 2100, height = 1900, res = 200, bg = "#fcfcfb")
  on.exit(dev.off())
  layout(rbind(c(1L, 1L), matrix(2:9, 4L, 2L, byrow = TRUE)), heights = c(0.7, rep(2.2, 4L)))
  par(mar = rep(0, 4))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  text(0.5, 0.72, "One-day tail forecasts by swap book", cex = 1.32, col = col["ink"])
  legend(0.5, 0.24, unname(shocks), horiz = TRUE, xjust = 0.5, yjust = 0.5,
         col = colours, pch = symbols, bty = "n", cex = 0.85)
  par(mar = c(2.6, 4.3, 1.6, 0.7), mgp = c(2.35, 0.5, 0),
      col.axis = col["ink2"], col.lab = col["ink"], col.main = col["ink"],
      las = 1, bty = "n", tcl = -0.25, cex.axis = 0.83, cex.main = 0.88)
  for (i in seq_len(nrow(variants))) {
    v <- variants[i, ]
    label <- paste(vol_names[[v$vol]], dist_names[[v$dist]], sep = " / ")
    for (metric in c("breach", "score")) {
      is_breach <- metric == "breach"
      data <- if (is_breach) breach else scores
      d <- data[data$vol == v$vol & data$dist == v$dist, ]
      y <- if (is_breach) 100 * d$rate99 else d$dm_mean
      ylim <- if (is_breach) breach_ylim else score_ylim
      ylab <- if (is_breach) "99% VaR breaches (%)" else "FZ0: t minus Gaussian"
      plot(NA, xlim = c(0.55, length(books) + 0.45), ylim = ylim, xaxt = "n",
           xlab = "", ylab = ylab, main = label)
      abline(h = axTicks(2), col = col["grid"])
      abline(h = if (is_breach) 1 else 0, lty = 2L, col = col["ink2"])
      axis(1, seq_along(books), unname(books), cex.axis = 0.76)
      x <- match(d$book, names(books)) + offsets[d$shock]
      points(x, y, col = colours[d$shock], pch = symbols[d$shock], cex = 1.05)
    }
  }

}

rf_t <- "validation/results/risk_backtest_t.rds"
if (file.exists(rf_t)) {
  if (!exists("out") || !exists("col", inherits = FALSE)) {
    out <- "docs/figures"
    col <- c(blue = "#2a78d6", orange = "#eb6834", ink = "#0b0b0b", ink2 = "#52514e", grid = "#e4e3df")
  }
  risk_t_figure(readRDS(rf_t), out, col)
}
