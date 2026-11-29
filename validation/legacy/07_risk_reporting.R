# Milestone 7: Risk & Greeks reporting
suppressPackageStartupMessages({
  library(plotly)
})

library(rateslmm)

logger_info("Bootstrapping OIS...")
ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE)
ois$rate <- as.numeric(ois$rate)
val_date <- as.Date(Sys.Date())
disc <- ois_bootstrap(ois, valuation_date = val_date, fixed_leg_freq="1M", fixed_leg_dcc="ACT/360", spot_lag=2L)

logger_info("Sample instruments for risk demo:")
# Caplet (Black) parameters from curve
Tcap <- add_tenor(val_date, "2Y")
DFcap <- disc$interpolate(Tcap)
tau <- day_count_fraction(val_date, Tcap, "ACT/365F")
delta <- 0.5  # assume 6M accrual
F <- 0.035; K <- 0.035; vol <- 0.20
cap_tbl <- risk_table_caplet_black(F,K,vol,tau,DFcap,delta)

# ATM payer swaption 2Yx5Y
T0 <- add_tenor(val_date, "2Y"); Tend <- add_tenor(T0, "5Y")
sa <- swap_annuity_and_forward(disc, val_date, T0, Tend, "30E/360", "1Y")
A <- sa$A; Fw <- sa$F; Kswap <- Fw; vol_atm <- 0.18; tau_sw <- day_count_fraction(val_date, T0, "ACT/365F")
swn_tbl <- risk_table_swaption_black(A,Fw,Kswap,vol_atm,tau_sw)

risk_df <- rbind(cap_tbl, swn_tbl)
print(risk_df)

# Plot bar chart of Greeks
p <- plot_ly(risk_df, x=~instrument, y=~delta_F, type='bar', name='Delta_F') %>%
  add_trace(y=~vega, name='Vega') %>%
  layout(title="Greeks (Delta_F and Vega)", barmode='group', yaxis=list(title="Sensitivity"))

htmlwidgets::saveWidget(as_widget(p), "notebooks/risk_greeks_bars.html", selfcontained = TRUE)

# Scenario P&L demo for swaption under OIS shifts
scn <- scenario_pnl_swaption_black(A, Fw, Kswap, vol_atm, tau_sw, disc, shape=c("parallel","twist","butterfly"), magnitude_bp=10)
print(scn)

p2 <- plot_ly(scn, x=~shape, y=~pnl, type='bar') %>%
  layout(title="Scenario P&L (Swaption Black) for +10bp OIS shifts", yaxis=list(title="ΔPV"))

htmlwidgets::saveWidget(as_widget(p2), "notebooks/risk_scenarios_bars.html", selfcontained = TRUE)

logger_info("Milestone 7 risk reporting complete. Open notebooks/*.html for charts.")
