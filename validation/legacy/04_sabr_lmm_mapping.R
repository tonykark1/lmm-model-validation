# Milestone 4: LMM core + SABR smiles + mapping
suppressPackageStartupMessages({
  library(plotly)
})

library(rateslmm)

logger_info("Bootstrapping OIS and 3M projection curve...")
ois <- read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE)
ois$rate <- as.numeric(ois$rate)
val_date <- as.Date(Sys.Date())
disc <- ois_bootstrap(ois, valuation_date = val_date, fixed_leg_freq="1M", fixed_leg_dcc="ACT/360", spot_lag=2L)

# Simple 3M projection instruments
dep3m <- read.csv(system.file("extdata", "deposits_3m.csv", package = "rateslmm"), stringsAsFactors = FALSE); dep3m$rate <- as.numeric(dep3m$rate)
swp3m <- read.csv(system.file("extdata", "swaps_3m.csv", package = "rateslmm"), stringsAsFactors = FALSE); swp3m$rate <- as.numeric(swp3m$rate)
proj3m <- projection_curve_bootstrap(disc, valuation_date = val_date, float_freq="3M", float_dcc="ACT/360",
                                     deposits=dep3m, swaps=swp3m, fixed_leg_freq="1Y", fixed_leg_dcc="30E/360", spot_lag=2L)

# Build tenor grid
tenor <- tenor_from_projection(proj3m$forwards, valuation_date = val_date)

# Synthetic caplet smiles (for three expiries T1, T4, T8, for example)
# Create strikes around forward with +/- 200bp wings
pick_idx <- c(1, 4, 8)
smiles <- list()
for (idx in pick_idx) {
  F <- tenor$F0[idx]
  Texp <- tenor$T[idx]
  ks <- seq(F*0.6, F*1.4, length.out=7)
  # generate synthetic vols with typical smile: higher on wings
  base <- 0.25 - 0.02*log(1+Texp)  # decays with maturity
  vols <- base + 0.10 * ((ks/F - 1)^2)
  smiles[[as.character(idx)]] <- data.frame(idx=idx, K=ks, vol=vols, F=F, T=Texp)
}

logger_info("Calibrating SABR (beta=0.5) to each expiry's smile...")
sabr_params <- data.frame(idx=integer(), alpha=numeric(), beta=numeric(), rho=numeric(), nu=numeric(), stringsAsFactors = FALSE)
atm_caplet_vols <- rep(NA_real_, length(tenor$F0))
for (name in names(smiles)) {
  sm <- smiles[[name]]
  fit <- calibrate_sabr(sm$K, sm$vol, sm$F[1], sm$T[1], beta=0.5)
  sabr_params <- rbind(sabr_params, data.frame(idx=sm$idx[1], alpha=fit$alpha, beta=fit$beta, rho=fit$rho, nu=fit$nu))
  # ATM vol from SABR
  atm_caplet_vols[sm$idx[1]] <- sabr_black_vol(F=sm$F[1], K=sm$F[1], T=sm$T[1], alpha=fit$alpha, beta=fit$beta, rho=fit$rho, nu=fit$nu)
}

# Map to LMM instantaneous vols (constant per bucket)
vol_vec <- map_sabr_atm_to_lmm(atm_caplet_vols)
# For buckets without SABR quotes, fill by nearest known
for (i in seq_along(vol_vec)) {
  if (is.na(vol_vec[i])) {
    nearest <- which(!is.na(vol_vec))[which.min(abs(which(!is.na(vol_vec)) - i))]
    vol_vec[i] <- vol_vec[nearest]
  }
}

logger_info("Simulating LMM with exponential correlation (beta=0.1)...")
sim <- lmm_simulate(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=vol_vec, beta=0.1,
                    n_paths=2000L, n_steps_per_period=8L)

# Price a few ATM caplets and compare to Black from SABR ATM vol
cap_results <- data.frame(idx=pick_idx, K=NA_real_, MC=NA_real_, Black=NA_real_)
for (j in seq_along(pick_idx)) {
  i <- pick_idx[j]
  K <- tenor$F0[i]
  cap_results$K[j] <- K
  pay_date <- tenor$ends[i]
  # MC
  mc_price <- price_caplet_mc(sim, i, K, disc, pay_date)
  cap_results$MC[j] <- mc_price
  # Black price with ATM vol from SABR
  tau <- tenor$T[i]
  vol_atm <- atm_caplet_vols[i]
  # Black caplet price: DF * delta * BlackCall(F,K,vol,tau) with forward=F
  F <- tenor$F0[i]
  # reuse black from HW1F module if available; implement minimal here
  black_call <- function(F,K,vol,tau) {
    if (vol <= 0 || tau <= 0) return(max(F-K,0))
    s <- vol * sqrt(tau)
    d1 <- (log(F/K) + 0.5*s*s)/s
    d2 <- d1 - s
    F * pnorm(d1) - K * pnorm(d2)
  }
  DF <- disc$interpolate(pay_date)
  cap_results$Black[j] <- DF * tenor$deltas[i] * black_call(F, K, vol_atm, tau)
}
print(cap_results)

# Plot comparison
p_cap <- plot_ly(cap_results, x=~idx, y=~MC, type='bar', name='MC') %>%
  add_trace(y=~Black, type='bar', name='Black(SABR ATM)') %>%
  layout(title="ATM Caplet Prices: LMM MC vs Black(SABR ATM)", xaxis=list(title="Forward index (expiry)"), yaxis=list(title="Price"))

htmlwidgets::saveWidget(as_widget(p_cap), "notebooks/lmm_caplet_mc_vs_black.html", selfcontained = TRUE)

logger_info("Milestone 4 complete. Results saved under notebooks/.")
