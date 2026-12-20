source("R/risk_backtest.R")
source("validation/robust/es.R")
d <- read.csv("inst/extdata/ecb/ecb_aaa_svensson_daily.csv")
dates <- as.Date(d$date)
stopifnot(all(diff(dates) > 0))
zero <- apply(as.matrix(d[, c("beta0","beta1","beta2","beta3","tau1","tau2")]),
              1, function(p) svensson_zero(10, p))
base <- rolling_es(diff(1e4 * zero))
base$date <- dates[base$day + 1L]
summary_table <- do.call(rbind, lapply(c(0, .025, .05, .1), function(radius) {
  f <- stress_es(base, radius)
  data.frame(start = min(f$date), end = max(f$date), n = nrow(f), level = f$level[1],
             radius_bp = radius, var_breach_rate = mean(f$loss > f$var),
             mean_es_bp = mean(f$robust_es), mean_residual_bp = mean(f$residual))
}))
print(summary_table)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) write.csv(summary_table, args[1], row.names = FALSE)
