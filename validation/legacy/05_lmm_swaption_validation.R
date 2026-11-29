# Milestone 5: SABR smiles → LMM (swaption-consistent via Rebonato) + MC validation
suppressPackageStartupMessages({
  library(plotly)
})

library(rateslmm)

logger_info("Bootstrapping curves...")
ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE); ois$rate <- as.numeric(ois$rate)
val_date <- as.Date(Sys.Date())
disc <- ois_bootstrap(ois, valuation_date = val_date, fixed_leg_freq="1M", fixed_leg_dcc="ACT/360", spot_lag=2L)

dep3m <- read.csv(system.file("extdata", "deposits_3m.csv", package = "rateslmm"), stringsAsFactors = FALSE); dep3m$rate <- as.numeric(dep3m$rate)
swp3m <- read.csv(system.file("extdata", "swaps_3m.csv", package = "rateslmm"), stringsAsFactors = FALSE); swp3m$rate <- as.numeric(swp3m$rate)
proj3m <- projection_curve_bootstrap(disc, valuation_date = val_date, float_freq="3M", float_dcc="ACT/360",
                                     deposits=dep3m, swaps=swp3m, fixed_leg_freq="1Y", fixed_leg_dcc="30E/360", spot_lag=2L)
tenor <- tenor_from_projection(proj3m$forwards, val_date)

# Build a synthetic SABR smile grid for nodes: expiries = c(1Y,2Y,5Y), tenors = c(1Y,3Y,5Y)
expiries <- c("1Y","2Y","5Y"); tenors <- c("1Y","3Y","5Y")
quotes <- data.frame(expiry=character(), tenor=character(), K=numeric(), vol=numeric(), stringsAsFactors = FALSE)
grid <- expand.grid(expiry=expiries, tenor=tenors, stringsAsFactors = FALSE)

logger_info("Creating synthetic swaption smiles and calibrating SABR per node...")
sabr_atm <- data.frame(expiry=character(), tenor=character(), atm_vol=numeric(), stringsAsFactors = FALSE)
for (i in 1:nrow(grid)) {
  e <- grid$expiry[i]; t <- grid$tenor[i]
  T0 <- add_tenor(val_date, e); Tend <- add_tenor(T0, t)
  # compute forward swap F and annuity A for ATM
  sa <- swap_annuity_and_forward(disc, val_date, T0, Tend, "30E/360", "1Y")
  F <- sa$F; Texp <- day_count_fraction(val_date, T0, "ACT/365F")
  Ks <- seq(F*0.6, F*1.4, length.out=11)
  base <- 0.25 - 0.02*log(1+Texp)
  vols <- base + 0.12*((Ks/F - 1)^2)  # wingy smile
  quotes <- rbind(quotes, data.frame(expiry=e, tenor=t, K=Ks, vol=vols))
  # Calibrate SABR to get ATM vol for this node
  fit <- calibrate_sabr(Ks, vols, F, Texp, beta=0.5)
  atm <- sabr_black_vol(F, F, Texp, alpha=fit$alpha, beta=fit$beta, rho=fit$rho, nu=fit$nu)
  sabr_atm <- rbind(sabr_atm, data.frame(expiry=e, tenor=t, atm_vol=atm))
}

# Map grid nodes to LMM forward indices
logger_info("Building index map for swaption nodes...")
node_map <- build_swaption_grid_indices(proj3m$forwards, val_date, expiries, tenors)
# attach target ATM vols
node_map$atm_vol <- NA_real_
for (i in 1:nrow(node_map)) {
  r <- sabr_atm$sabr_atm[sabr_atm$expiry == node_map$expiry[i] & sabr_atm$tenor == node_map$tenor[i]]
}
# proper merge
node_map <- merge(node_map, sabr_atm, by=c("expiry","tenor"))
node_map <- node_map[order(node_map$i0), ]

# Correlation and calibration of sigma
R <- build_correlation(tenor$T, beta=0.1)
cal <- calibrate_lmm_sigma_to_atm(target_nodes = node_map, tenor_grid = tenor, discount_curve = disc, R = R, init_sigma = rep(0.20, length(tenor$F0)))
sigma <- cal$sigma
print(head(sigma))

# Validate with MC: price ATM payer swaptions across the grid and compare to Black(SABR ATM)
logger_info("Simulating LMM for MC swaption validation...")
sim <- lmm_simulate(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=sigma, beta=0.1, n_paths=3000L, n_steps_per_period=8L)

res <- data.frame(expiry=character(), tenor=character(), K=numeric(), MC=numeric(), Black=numeric(), error_bp=numeric(), stringsAsFactors = FALSE)
for (i in 1:nrow(node_map)) {
  e <- node_map$expiry[i]; t <- node_map$tenor[i]
  i0 <- node_map$i0[i]; jN <- node_map$jN[i]
  # ATM strike
  T0 <- node_map$expiry_date[i]; Tend <- node_map$end_date[i]
  sa <- swap_annuity_and_forward(disc, val_date, T0, Tend, "30E/360", "1Y")
  A <- sa$A; F <- sa$F; K <- F
  tau <- day_count_fraction(val_date, T0, "ACT/365F")
  # Black price with SABR ATM
  vol_atm <- node_map$atm_vol[i]
  black <- black_swaption_price(A, F, K, vol_atm, tau)
  # MC price via LMM
  pay_dates <- tenor$ends
  alphas <- tenor$deltas
  mc <- price_swaption_mc(sim, i0, jN, K, disc, pay_dates, alphas)
  res <- rbind(res, data.frame(expiry=e, tenor=t, K=K, MC=mc, Black=black, error_bp=1e4*(mc - black)))
}
print(res)

p <- plot_ly(res, x=~expiry, y=~tenor, z=~error_bp, type='heatmap') %>%
  layout(title="Swaption ATM price error (MC - Black[SABR]) in bp", xaxis=list(title="Expiry"), yaxis=list(title="Tenor"))
htmlwidgets::saveWidget(as_widget(p), "notebooks/lmm_swaption_mc_vs_black_errors.html", selfcontained = TRUE)

logger_info("Milestone 5 complete. See notebooks/ for plots.")
