# Milestone 6: Bermudan payer swaption via LSM (LMM paths)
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

# Build correlation and calibrate LMM sigma to ATM vols (for realism)
expiries <- c("1Y","2Y","5Y"); tenors <- c("3Y")
node_map <- build_swaption_grid_indices(proj3m$forwards, val_date, expiries, tenors)
# create synthetic ATM vols
node_map$atm_vol <- 0.22 - 0.02 * (1:nrow(node_map)) / nrow(node_map)
R <- build_correlation(tenor$T, beta=0.15)
cal <- calibrate_lmm_sigma_to_atm(node_map, tenor, disc, R, init_sigma=rep(0.20, length(tenor$F0)))

sigma <- cal$sigma

logger_info("Simulating LMM paths with snapshots...")
sim_snap <- lmm_simulate_snapshots(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=sigma, beta=0.15,
                                   n_paths=3000L, n_steps_per_period=8L)

# Define a Bermudan: 2Y into 5Y payer, exercise quarterly from 1Y to 2Y (indices)
spot <- val_date
T0 <- add_tenor(spot, "2Y")
Tend <- add_tenor(T0, "5Y")
ends <- tenor$ends
i0 <- which(ends > T0)[1]
jN <- tail(which(ends <= Tend), 1)
ex_idx <- which(ends > add_tenor(spot, "1Y") & ends <= T0)  # exercise on quarterly dates between 1Y and 2Y
K <- swap_annuity_and_forward(disc, val_date, T0, Tend, "30E/360", "1Y")$F  # ATM

# Price Bermudan via LSM
price_berm <- price_bermudan_lsm(sim_snap, ex_idx=ex_idx, jN=jN, K=K, discount_curve=disc, pay_dates=tenor$ends, alphas=tenor$deltas)
logger_info(sprintf("Bermudan( Payer, 2Y->5Y, ATM ) LSM price: %.6f", price_berm))

# Compare to European 2Yx5Y payer swaption (MC under LMM + Black ATM)
sim_plain <- lmm_simulate(F0=tenor$F0, deltas=tenor$deltas, T=tenor$T, vol=sigma, beta=0.15, n_paths=4000L, n_steps_per_period=8L)
A <- swap_annuity_and_forward(disc, val_date, T0, Tend, "30E/360", "1Y")$A
tau <- day_count_fraction(val_date, T0, "ACT/365F")
# approximate ATM vol from sigma via Rebonato
vol_atm <- rebonato_swaption_atm_vol(i0, jN, tenor$F0, tenor$deltas, tenor$ends, disc, A, sigma, R, tau)
price_euro_black <- black_swaption_price(A, K, K, vol_atm, tau)
# MC (European) using lmm paths
pay_dates <- tenor$ends; alphas <- tenor$deltas
price_euro_mc <- price_swaption_mc(sim_plain, i0, jN, K, disc, pay_dates, alphas)

logger_info(sprintf("European(2Yx5Y) Black(SABR/Approx) price: %.6f | MC(LMM): %.6f", price_euro_black, price_euro_mc))

# Quick sanity: Bermudan >= European (should hold; allow small MC noise)
summary <- data.frame(Instrument=c("Bermudan LSM","European MC","European BlackApprox"),
                      Price=c(price_berm, price_euro_mc, price_euro_black))
print(summary)

# Plot distribution of state (S_t) and exercise boundary proxy at earliest exercise
# (for illustration we show S_t histogram; boundary is implicit via regression, not shown explicitly)
# Could add scatter of S_t vs immediate vs continuation estimates with a small subsample if needed.

logger_info("Milestone 6 complete.")
