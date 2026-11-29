# OIS bootstrap validation script
suppressPackageStartupMessages({
  library(plotly)
})

library(rateslmm)

logger_info("Loading example OIS quotes...")
quotes <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE)
quotes$rate <- as.numeric(quotes$rate)

val_date <- as.Date(Sys.Date())  # use today's date

logger_info("Bootstrapping OIS curve...")
curve <- ois_bootstrap(quotes, valuation_date = val_date,
                       fixed_leg_freq = "1M",
                       fixed_leg_dcc = "ACT/360",
                       spot_lag = 2L,
                       holidays = as.Date(character()),
                       dc_for_time = "ACT/365F",
                       check_noarb = TRUE)

nodes <- curve$nodes
print(nodes)

# No-arbitrage check
check_no_arbitrage_df(nodes)

# Plot zero curve
p1 <- plot_ly(data = nodes[-1,], x = ~date, y = ~zero, type = 'scatter', mode = 'lines+markers') %>%
  layout(title = "Bootstrapped OIS Zero Curve (cont. comp)",
         xaxis = list(title = "Date"), yaxis = list(title = "Zero rate"))

# Plot discount factors
p2 <- plot_ly(data = nodes, x = ~date, y = ~df, type = 'scatter', mode = 'lines+markers') %>%
  layout(title = "Discount Factors", xaxis = list(title = "Date"), yaxis = list(title = "DF"))

# Save to HTML for easy viewing (optional)
htmlwidgets::saveWidget(as_widget(p1), "notebooks/ois_zero_curve.html", selfcontained = TRUE)
htmlwidgets::saveWidget(as_widget(p2), "notebooks/ois_df_curve.html", selfcontained = TRUE)

logger_info("Validation: Pricing identity check per maturity")
# Validate: R * sum(alpha_i * DF_i) ?= 1 - DF(T)
spot <- curve$meta$spot_date
for (i in seq_len(nrow(quotes))) {
  T_k <- as.Date(ois_bootstrap:::add_tenor(spot, quotes$tenor[i]))
}

# Recompute with internal schedule for reporting
acc_schedule <- function(start_date, end_date, freq) {
  dates <- c(start_date)
  cur <- start_date
  repeat {
    nxt <- ois_bootstrap:::add_tenor(cur, freq)
    if (nxt >= end_date) { dates <- c(dates, end_date); break }
    dates <- c(dates, nxt); cur <- nxt
  }
  dates
}

for (k in seq_len(nrow(quotes))) {
  T_k <- add_tenor(spot, quotes$tenor[k])
  sched <- acc_schedule(spot, T_k, "1M")
  alphas <- vapply(1:(length(sched)-1), function(j) day_count_fraction(sched[j], sched[j+1], "ACT/360"), numeric(1))
  dfs <- vapply(sched[-1], function(d) curve$interpolate(d), numeric(1))
  LHS <- quotes$rate[k] * sum(alphas * dfs)
  RHS <- 1 - curve$interpolate(T_k)
  cat(sprintf("%-4s | LHS=%1.10f  RHS=%1.10f  abs diff=%1.3e\n", quotes$tenor[k], LHS, RHS, abs(LHS-RHS)))
}

logger_info("Done. Open notebooks/ois_zero_curve.html and notebooks/ois_df_curve.html for plots.")
