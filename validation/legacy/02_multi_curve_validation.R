# Multi-curve (Projection) validation
suppressPackageStartupMessages({
  library(plotly)
})

library(rateslmm)

logger_info("Loading market data...")
ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE)
ois$rate <- as.numeric(ois$rate)

dep3m <- read.csv(system.file("extdata", "deposits_3m.csv", package = "rateslmm"), stringsAsFactors = FALSE)
dep3m$rate <- as.numeric(dep3m$rate)
swp3m <- read.csv(system.file("extdata", "swaps_3m.csv", package = "rateslmm"), stringsAsFactors = FALSE)
swp3m$rate <- as.numeric(swp3m$rate)

dep6m <- read.csv(system.file("extdata", "deposits_6m.csv", package = "rateslmm"), stringsAsFactors = FALSE)
dep6m$rate <- as.numeric(dep6m$rate)
swp6m <- read.csv(system.file("extdata", "swaps_6m.csv", package = "rateslmm"), stringsAsFactors = FALSE)
swp6m$rate <- as.numeric(swp6m$rate)

val_date <- as.Date(Sys.Date())

logger_info("Bootstrapping OIS discount curve...")
disc <- ois_bootstrap(ois, valuation_date = val_date,
                      fixed_leg_freq = "1M",
                      fixed_leg_dcc = "ACT/360",
                      spot_lag = 2L,
                      dc_for_time = "ACT/365F",
                      check_noarb = TRUE)

logger_info("Bootstrapping 3M projection curve...")
proj3m <- projection_curve_bootstrap(discount_curve = disc,
                                     valuation_date = val_date,
                                     float_freq = "3M", float_dcc = "ACT/360",
                                     deposits = dep3m, swaps = swp3m,
                                     fixed_leg_freq = "1Y", fixed_leg_dcc = "30E/360",
                                     spot_lag = 2L)

logger_info("Bootstrapping 6M projection curve...")
proj6m <- projection_curve_bootstrap(discount_curve = disc,
                                     valuation_date = val_date,
                                     float_freq = "6M", float_dcc = "ACT/360",
                                     deposits = dep6m, swaps = swp6m,
                                     fixed_leg_freq = "1Y", fixed_leg_dcc = "30E/360",
                                     spot_lag = 2L)

# Diagnostics: par swap fit
spot <- disc$meta$spot_date
mats3m <- as.Date(vapply(swp3m$tenor, function(x) add_tenor(spot, x), spot))
fit3m <- data.frame(tenor = swp3m$tenor, quoted = swp3m$rate,
                    model = vapply(mats3m, proj3m$par_swap, numeric(1)))
mats6m <- as.Date(vapply(swp6m$tenor, function(x) add_tenor(spot, x), spot))
fit6m <- data.frame(tenor = swp6m$tenor, quoted = swp6m$rate,
                    model = vapply(mats6m, proj6m$par_swap, numeric(1)))

logger_info("Calibration errors (absolute, bp):")
fit3m$abs_bp <- 1e4 * abs(fit3m$model - fit3m$quoted)
fit6m$abs_bp <- 1e4 * abs(fit6m$model - fit6m$quoted)
print(fit3m)
print(fit6m)

# Plot forward curves
f3 <- proj3m$forwards
f6 <- proj6m$forwards

p_fwd <- plot_ly() %>%
  add_trace(data=f3, x=~end, y=~F, type='scatter', mode='lines+markers', name='3M Forwards') %>%
  add_trace(data=f6, x=~end, y=~F, type='scatter', mode='lines+markers', name='6M Forwards') %>%
  layout(title="Projection Forward Curves", xaxis=list(title="End date"), yaxis=list(title="Forward rate"))

# Plot OIS zero curve for reference
zeros <- disc$nodes[-1, c("date","zero")]
p_ois <- plot_ly(data=zeros, x=~date, y=~zero, type='scatter', mode='lines+markers') %>%
  layout(title="OIS Zero Curve", xaxis=list(title="Date"), yaxis=list(title="Zero rate (cc)"))

htmlwidgets::saveWidget(as_widget(p_fwd), "notebooks/projection_forwards.html", selfcontained = TRUE)
htmlwidgets::saveWidget(as_widget(p_ois), "notebooks/ois_zero_curve_m2.html", selfcontained = TRUE)

logger_info("Stress: +5bp parallel shift on discount DFs (approx via zeros up by 5bp)")
# simple stress: bump OIS zeros by +5bp and recompute par rates
bumped_disc <- disc
bumped_nodes <- disc$nodes
bumped_nodes$zero <- bumped_nodes$zero + 0.0005
# recompute DFs from bumped zeros: DF = exp(-zero * tau)
bumped_nodes$df <- exp(-bumped_nodes$zero * bumped_nodes$tau)
bumped_disc$nodes <- bumped_nodes
bumped_disc$interpolate <- function(qd) {
  interp_log_linear_df(bumped_nodes$date, bumped_nodes$df, qd, dc_convention = disc$meta$dc_for_time)
}
proj3m_bump <- projection_curve_bootstrap(discount_curve = bumped_disc,
                                          valuation_date = val_date,
                                          float_freq = "3M", float_dcc = "ACT/360",
                                          deposits = dep3m, swaps = swp3m,
                                          fixed_leg_freq = "1Y", fixed_leg_dcc = "30E/360",
                                          spot_lag = 2L)
fit3m_bumped <- data.frame(tenor = swp3m$tenor, quoted = swp3m$rate,
                           model = vapply(mats3m, proj3m_bump$par_swap, numeric(1)))
fit3m_bumped$delta_bp <- 1e4 * (fit3m_bumped$model - fit3m$model)
print(fit3m_bumped)

logger_info("Saved plots to notebooks/projection_forwards.html and notebooks/ois_zero_curve_m2.html")
logger_info("Milestone 2 validation complete.")
