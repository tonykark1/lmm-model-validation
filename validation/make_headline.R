# Headline chart for the README (Headline.png / Headline.pdf), from validation/results/cross_model.rds.
#   Rscript validation/make_headline.R
x <- readRDS("validation/results/cross_model.rds")
v <- c("Hull-White 1F tree" = x$hw$berm_bp,
       "LMM, correlation decay 0.10" = x$lmm$berm_bp[x$lmm$beta == 0.1],
       "LMM, correlation decay 1.00" = x$lmm$berm_bp[x$lmm$beta == 1])
blue <- "#24589A"; ink <- "#14283C"; muted <- "#55657A"; track <- "#E1E7EC"
draw <- function() {
  op <- par(mar = c(0, 0, 0, 0), family = "sans"); on.exit(par(op))
  plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  rect(0, 0.975, 1, 1, col = blue, border = NA)
  text(0.06, 0.90, "MODEL VALIDATION NOTES / RATES", adj = 0, font = 2, col = blue, cex = 1.1)
  text(0.06, 0.80, "Same Europeans, different Bermudan", adj = 0, font = 2, col = ink, cex = 2.4)
  text(0.06, 0.70, "5y Bermudan payer swaption, basis points of notional. Both models fitted to the same",
       adj = 0, col = muted, cex = 1.15)
  text(0.06, 0.65, "co-terminal European swaptions (agreeing within 4.5 bp).", adj = 0, col = muted, cex = 1.15)
  y <- c(0.52, 0.41, 0.30); x0 <- 0.40; x1 <- 0.82; s <- (x1 - x0) / max(v)
  for (i in seq_along(v)) {
    text(0.06, y[i], names(v)[i], adj = 0, col = muted, cex = 1.25)
    rect(x0, y[i] - 0.022, x1, y[i] + 0.022, col = track, border = NA)
    rect(x0, y[i] - 0.022, x0 + v[i] * s, y[i] + 0.022, col = blue, border = NA)
    text(x1 + 0.025, y[i], sprintf("%.2f", v[i]), adj = 0, font = 2, col = ink, cex = 1.3)
  }
  text(0.06, 0.17, "Illustrative curves and model-generated vol targets. LMM exercise policy by Longstaff-Schwartz.",
       adj = 0, col = muted, cex = 1.0)
  text(0.06, 0.09, "Source: github.com/tonykark1/lmm-model-validation (validation/results/cross_model.rds)",
       adj = 0, font = 2, col = blue, cex = 1.0)
  text(0.06, 0.04, "Antonios Karkantzelis. Built with AI coding assistants (Claude, Codex); results reproducible and checked by CI.",
       adj = 0, col = muted, cex = 0.9)
}
png("Headline.png", width = 1800, height = 1000, res = 150); draw(); invisible(dev.off())
pdf("Headline.pdf", width = 12, height = 6.67); draw(); invisible(dev.off())
