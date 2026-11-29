# End-to-end pipeline: Rscript scripts/run_all.R [configs/default.yaml]
suppressPackageStartupMessages({ library(yaml); library(rateslmm) })
args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "configs/default.yaml"
cfg <- yaml::yaml.load_file(cfg_path)
ext <- function(p) if (file.exists(p)) p else system.file("extdata", p, package = "rateslmm", mustWork = TRUE)
for (k in grep("_csv$", names(cfg), value = TRUE)) cfg[[k]] <- ext(cfg[[k]])
dir.create("artifacts", showWarnings = FALSE)
logger_info("Reading config from %s", cfg_path)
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
logger_info("Bootstrapping OIS curve...")
disc <- ois_bootstrap(ois, valuation_date = val_date, fixed_leg_freq="1M", fixed_leg_dcc="ACT/360", spot_lag=2L)
saveRDS(disc, file="artifacts/ois_curve.rds")

logger_info("Bootstrapping 3M projection curve...")
proj3m <- projection_curve_bootstrap(disc, valuation_date = val_date, float_freq="3M", float_dcc="ACT/360", deposits=dep3m, swaps=swp3m, fixed_leg_freq="1Y", fixed_leg_dcc="30E/360")
saveRDS(proj3m, file="artifacts/proj3m.rds")

# ATM surface
logger_info("Building ATM swaption surface...")
surf_atm <- build_atm_surface(atm, valuation_date = val_date)
saveRDS(surf_atm, file="artifacts/atm_surface.rds")

# HW1F calibration
logger_info("Calibrating HW1F to ATM...")
cal_hw <- calibrate_hw1f_atm(disc, valuation_date = val_date, quotes = atm, fixed_leg_dcc="30E/360", fixed_leg_freq="1Y", a_init=0.03, sigma_init=0.01)
saveRDS(cal_hw, file="artifacts/hw1f_params.rds")

# LMM σ calibration via Rebonato
logger_info("Calibrating LMM sigma to ATM vols via Rebonato...")
tenor <- tenor_from_projection(proj3m$forwards, valuation_date = val_date)
expiries <- unique(atm$expiry); tenors <- unique(atm$tenor)
nodes <- build_swaption_grid_indices(proj3m$forwards, valuation_date = val_date, expiries = expiries, tenors = tenors)
# Build ATM vector by computing F and implied vol (assuming atm vols from table)
nodes <- merge(nodes, atm, by=c("expiry","tenor"))
colnames(nodes)[colnames(nodes)=="vol"] <- "atm_vol"
R <- build_correlation(tenor$T, beta=0.1)
cal_sigma <- calibrate_lmm_sigma_to_atm(nodes, tenor, disc, R, init_sigma = rep(0.20, length(tenor$F0)))
sigma <- cal_sigma$sigma
saveRDS(list(sigma=sigma, beta=0.1), file="artifacts/lmm_sigma.rds")
saveRDS(R, file="artifacts/correlation.rds")

logger_info("Done. Artifacts saved under artifacts/")
