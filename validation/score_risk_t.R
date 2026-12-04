# Compare paired Gaussian and Student-t forecasts on common dates and books.
# Needs the two raw RDS files from run_risk_backtest.R and run_risk_backtest_t.R.
suppressMessages(library(rateslmm))
g <- readRDS("validation/results/risk_backtest_raw.rds")$pnl
tr <- readRDS("validation/results/risk_backtest_t_raw.rds")
g <- g[g$corr == "full" & g$vol %in% c("hist250", "ewma97") & g$dist %in% c("sln", "n"), ]
g$shock <- "gauss"
pnl <- rbind(g[, names(tr$pnl)], tr$pnl)
periods <- list(all = c("2007-01-01", "2030-01-01"), pre2014 = c("2007-01-01", "2013-12-31"),
                neg2014_2021 = c("2014-01-01", "2021-12-31"), post2022 = c("2022-01-01", "2030-01-01"))
summ <- lapply(periods, function(p) risk_backtest_summary(pnl, p[1], p[2]))

# Pair daily FZ0 losses and use the same sampling as the calibration summary.
dm_by_period <- lapply(periods, function(p) {
  in_period <- pnl$date >= as.Date(p[1]) & pnl$date <= as.Date(p[2])
  period_pnl <- pnl[in_period, ]
  groups <- split(period_pnl, with(period_pnl, interaction(vol, dist, horizon, book, drop = TRUE)))
  rows <- lapply(groups, function(d) {
    base <- d[d$shock == "gauss", ]
    stopifnot(!anyDuplicated(base$date))
    base <- base[order(base$date), ]
    h <- base$horizon[1]
    if (h > 1L) base <- base[seq(1L, nrow(base), by = h), ]
    gauss_score <- fz0_loss(-base$realized, base$var975, base$es975)
    do.call(rbind, lapply(c("t5", "t_est"), function(shock) {
      t <- d[d$shock == shock, ]
      stopifnot(!anyDuplicated(t$date))
      t <- t[match(base$date, t$date), ]
      stopifnot(identical(t$date, base$date), isTRUE(all.equal(t$realized, base$realized)))
      t_score <- fz0_loss(-t$realized, t$var975, t$es975)
      stopifnot(all(is.finite(gauss_score)), all(is.finite(t_score)))
      comparison <- dm_test(t_score - gauss_score, lag = if (h > 1L) 2L else 5L)
      data.frame(vol = base$vol[1], dist = base$dist[1], horizon = h, book = base$book[1],
                 shock = shock, n = nrow(base), fz0_gauss = mean(gauss_score), fz0_t = mean(t_score),
                 dm_mean = comparison[["mean"]], dm_t = comparison[["t"]], dm_p = comparison[["p_value"]])
    }))
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
})
dm <- dm_by_period$all
nu <- tr$diag[tr$diag$shock == "t_est", c("date", "vol", "dist", "nu")]
saveRDS(list(summary = summ, dm = dm, dm_by_period = dm_by_period, nu = nu, n_paths = tr$n_paths),
        "validation/results/risk_backtest_t.rds")

options(width = 220)
s <- summ$all
cat("1-day 99% VaR breach rates and ES diagnostics, full period:\n")
print(s[s$horizon == 1, c("vol", "dist", "shock", "book", "n", "exc99", "rate99", "kupiec_p",
                         "christ_p", "es_z2", "berk_p", "red_share", "fz0")], digits = 3, row.names = FALSE)
cat("\nPaired FZ0 Diebold-Mariano, t minus Gaussian (negative = t better):\n")
print(dm, digits = 3, row.names = FALSE)
cat("\nFZ0 by period, nominal 5% Diebold-Mariano rejections:\n")
for (period in names(dm_by_period)) {
  cat(period, "\n")
  x <- dm_by_period[[period]]
  print(aggregate(cbind(lower = x$dm_mean < 0, significantly_lower = x$dm_mean < 0 & x$dm_p < 0.05,
                        significantly_higher = x$dm_mean > 0 & x$dm_p < 0.05),
                  x[c("horizon", "shock")], sum), row.names = FALSE)
}
cat("\nFitted nu:\n")
print(tapply(nu$nu, nu$vol, summary))
