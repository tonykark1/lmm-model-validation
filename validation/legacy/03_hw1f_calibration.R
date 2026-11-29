# Milestone 3: ATM surface + HW1F calibration
suppressPackageStartupMessages({
  library(plotly)
})

library(rateslmm)

logger_info("Loading OIS and ATM swaption data...")
ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE)
ois$rate <- as.numeric(ois$rate)
atmq <- read.csv(system.file("extdata", "atm_swaptions.csv", package = "rateslmm"), stringsAsFactors = FALSE)
atmq$vol <- as.numeric(atmq$vol)

val_date <- as.Date(Sys.Date())

logger_info("Bootstrapping OIS discount curve...")
disc <- ois_bootstrap(ois, valuation_date = val_date,
                      fixed_leg_freq = "1M", fixed_leg_dcc = "ACT/360",
                      spot_lag = 2L, dc_for_time = "ACT/365F", check_noarb = TRUE)

logger_info("Building ATM surface...")
surf <- build_atm_surface(atmq, valuation_date = val_date)

logger_info("Calibrating HW1F to ATM vols...")
cal <- calibrate_hw1f_atm(disc, valuation_date = val_date, quotes = atmq,
                          fixed_leg_dcc = "30E/360", fixed_leg_freq = "1Y",
                          a_init = 0.03, sigma_init = 0.01)
print(cal)

# Evaluate model-implied vols on quoted grid
results <- atmq
results$model_vol <- NA_real_
results$error_bp <- NA_real_
for (i in seq_len(nrow(results))) {
  T0 <- add_tenor(val_date, results$expiry[i])
  Tend <- add_tenor(T0, results$tenor[i])
  sch <- swap_annuity_and_forward(disc, val_date, T0, Tend, "30E/360", "1Y")
  A <- sch$A; F <- sch$F; K <- F
  tau <- day_count_fraction(val_date, T0, "ACT/365F")
  price_model <- hw1f_payer_swaption_price(disc, val_date, T0, Tend, K, cal$a, cal$sigma, "30E/360", "1Y")
  results$model_vol[i] <- implied_vol_black(price_model, A, F, K, tau)
  results$error_bp[i] <- 1e4 * (results$model_vol[i] - results$vol[i])
}
print(results)

# Heatmap of errors
results$label <- paste0(results$expiry, " x ", results$tenor)
p <- plot_ly(results, x = ~expiry, y = ~tenor, z = ~error_bp, type = "heatmap") %>%
  layout(title = "HW1F ATM vol errors (bp)", xaxis=list(title="Expiry"), yaxis=list(title="Tenor"))
htmlwidgets::saveWidget(as_widget(p), "notebooks/hw1f_calib_error_heatmap.html", selfcontained = TRUE)

logger_info("Calibration done. Plots saved to notebooks/.")
