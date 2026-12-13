# End-to-end pipeline: Rscript scripts/run_all.R [configs/default.yaml]
suppressPackageStartupMessages({ library(yaml); library(rateslmm) })
args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "configs/default.yaml"
cfg <- yaml::yaml.load_file(cfg_path)
ext <- function(p) if (file.exists(p)) p else system.file("extdata", p, package = "rateslmm", mustWork = TRUE)
for (k in grep("_csv$", names(cfg), value = TRUE)) cfg[[k]] <- ext(cfg[[k]])
dir.create("artifacts", showWarnings = FALSE)
log_msg <- function(fmt, ..., level = "INFO") message(sprintf("[%s] %s %s", level, format(Sys.time(), "%H:%M:%S"), sprintf(fmt, ...)))
log_msg("Reading config from %s", cfg_path)
val_date <- as.Date(cfg$valuation_date)

# Load data
ois <- read.csv(cfg$ois_csv, stringsAsFactors = FALSE); ois$rate <- as.numeric(ois$rate)
dep3m <- read.csv(cfg$deposits_3m_csv, stringsAsFactors = FALSE); dep3m$rate <- as.numeric(dep3m$rate)
swp3m <- read.csv(cfg$swaps_3m_csv, stringsAsFactors = FALSE); swp3m$rate <- as.numeric(swp3m$rate)
atm <- read.csv(cfg$atm_swaptions_csv, stringsAsFactors = FALSE); atm$vol <- as.numeric(atm$vol)

# Holidays
hol_target <- load_holidays(cfg$holidays_target_csv)
hol_usny <- load_holidays(cfg$holidays_usny_csv)

# Curves
log_msg("Bootstrapping OIS curve...")
disc <- ois_bootstrap(ois, valuation_date = val_date, fixed_leg_freq="1M", fixed_leg_dcc="ACT/360", spot_lag=2L)
saveRDS(disc, file="artifacts/ois_curve.rds")

log_msg("Bootstrapping 3M projection curve...")
proj3m <- projection_curve_bootstrap(disc, valuation_date = val_date, float_freq="3M", float_dcc="ACT/360", deposits=dep3m, swaps=swp3m, fixed_leg_freq="1Y", fixed_leg_dcc="30E/360")
saveRDS(proj3m, file="artifacts/proj3m.rds")

# ATM surface
log_msg("Building ATM swaption surface...")
surf_atm <- build_atm_surface(atm, valuation_date = val_date)
saveRDS(surf_atm, file="artifacts/atm_surface.rds")

# HW1F calibration
log_msg("Calibrating HW1F to ATM...")
cal_hw <- calibrate_hw1f_atm(disc, valuation_date = val_date, quotes = atm, fixed_leg_dcc="30E/360", fixed_leg_freq="1Y", a_init=0.03, sigma_init=0.01)
saveRDS(cal_hw, file="artifacts/hw1f_params.rds")

# LMM calibration: caps -> vols (abcd + k_i), swaptions -> correlation (Hull-White 2000 formula)
log_msg("Stripping caplet vols and calibrating abcd...")
tenor <- tenor_from_projection(proj3m$forwards, valuation_date = val_date)
caps <- read.csv(cfg$cap_vols_csv)
strip <- strip_caplet_vols(tenor, disc$interpolate(tenor$ends), caps)
abcd <- calibrate_abcd(tenor$T_fix, strip$vol)
k <- ifelse(is.na(abcd$k), 1, abcd$k)
vol_fun <- lmm_abcd_vol_fun(abcd$par, tenor$T_fix, k)
log_msg("abcd RMSE %.1f vol bp, k in [%.3f, %.3f]", abcd$rmse_bp, min(k), max(k))

log_msg("Calibrating correlation decay to ATM swaptions via the Hull-White (2000) formula...")
grid <- swaption_grid_indices(tenor, tenor_years(atm$expiry), tenor_years(atm$tenor))
grid <- merge(grid, data.frame(expiry = tenor_years(atm$expiry), tenor = tenor_years(atm$tenor), vol = atm$vol))
skipped <- sum(is.na(grid$b)); grid <- grid[!is.na(grid$b), ]
if (skipped) log_msg("%d swaption quote(s) extend beyond the curve and were skipped", skipped, level = "WARN")
grid$m <- 4L
corr <- calibrate_correlation_beta(tenor, grid, vol_fun)
log_msg("beta = %.4f, swaption RMSE %.1f vol bp", corr$beta, corr$rmse_bp)
saveRDS(list(abcd = abcd, k = k, beta = corr$beta, swaption_fit = corr$fit), file = "artifacts/lmm_calibration.rds")

log_msg("Done. Artifacts saved under artifacts/")
