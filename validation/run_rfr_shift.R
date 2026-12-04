# Roadmap C and A: RFR forward market model and displaced-diffusion LMM.
#   Rscript validation/run_rfr_shift.R [n_paths]
# Saves validation/results/rfr_shift.rds for the report and figures 10-11.
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
n_paths <- if (length(args) >= 1) as.integer(args[1]) else 200000L
t0 <- Sys.time()

# --- C1. Real ESTR: how fast does the unknown part of a compounded rate decay?
fix <- estr_fixings()
st <- estr_accrual_study(fix, months = 3L)
sd_bp <- apply(st$errors, 2, stats::sd) * 1e4
decay <- data.frame(fraction = st$fractions, sd_bp = sd_bp, ratio = sd_bp / sd_bp[1],
                    fmm_linear = (1 - st$fractions)^1.5, no_decay = (1 - st$fractions)^0.5)
fit_p <- stats::coef(stats::nls(ratio ~ (1 - fraction)^p, decay[decay$fraction < 1, ], start = list(p = 1)))[["p"]]

# --- C2. RFR caplets on the latest ECB curve: Monte Carlo vs decayed-variance Black
ecb <- ecb_yield_curves()
last <- nrow(ecb)
F_now <- as.numeric(svensson_forwards(ecb[last, 2:7], n_fwd = 20L))
N <- 20L; T_fix <- 0.25 * (0:(N - 1)); T_pay <- T_fix + 0.25; d <- rep(0.25, N); sig <- 0.2
sim_r <- lmm_simulate(F_now, d, T_fix, T_pay, vol = rep(sig, N), beta = 0.3, n_paths = n_paths,
                      antithetic = TRUE, rate = "rfr", seed = 11L)
rfr_caplets <- do.call(rbind, lapply(c(1L, 2L, 8L, 20L), function(i) {
  mc <- price_caplet_mc(sim_r, i, F_now[i]); bl <- price_caplet_black(sim_r, i, F_now[i], sig)
  data.frame(i = i, start = T_fix[i], end = T_pay[i], vol_eff = rfr_caplet_vol(sig, T_fix[i], T_pay[i]),
             mc_bp = 1e4 * mc$price, se_bp = 1e4 * mc$se, black_bp = 1e4 * bl, z = (mc$price - bl) / mc$se)
}))

# --- A1. Negative rates: the ECB curve on its most negative day
front <- svensson_forwards(ecb[, 2:7], n_fwd = 20L)
neg_day <- which.min(rowMeans(front))
F_neg <- as.numeric(front[neg_day, ])
lognormal_error <- tryCatch({ lmm_simulate(F_neg, d, T_fix, T_pay, vol = rep(0.2, N), n_paths = 10L); "ran" },
                            error = function(e) conditionMessage(e))
shift <- 0.03; vol_n <- 0.006                     # 60 bp normal ATM vol for every caplet
sv <- vapply(seq_len(N), function(i) normal_to_shifted_vol(vol_n, F_neg[i], max(T_fix[i], 0.25), shift), numeric(1))
sim_s <- lmm_simulate(F_neg, d, T_fix, T_pay, vol = sv, beta = 0.3, n_paths = n_paths, antithetic = TRUE,
                      shift = shift, seed = 12L)
sim_sp <- lmm_simulate(F_neg, d, T_fix, T_pay, vol = sv, beta = 0.3, n_paths = n_paths, antithetic = TRUE,
                       shift = shift, measure = "spot", seed = 13L)
neg_caplets <- do.call(rbind, lapply(c(4L, 8L, 16L, 20L), function(i) do.call(rbind, lapply(c(-0.005, 0, 0.005), function(m) {
  K <- F_neg[i] + m; mc <- price_caplet_mc(sim_s, i, K); bl <- price_caplet_black(sim_s, i, K, sv[i])
  data.frame(i = i, expiry = T_fix[i], F_bp = 1e4 * F_neg[i], K_bp = 1e4 * K, mc_bp = 1e4 * mc$price,
             se_bp = 1e4 * mc$se, black_bp = 1e4 * bl, z = (mc$price - bl) / mc$se)
}))))
S0 <- lmm_swap_rate0(sim_s, 8, 20)$S0
sw_t <- price_swaption_mc(sim_s, 8, 20, S0); sw_s <- price_swaption_mc(sim_sp, 8, 20, S0)
neg_share <- mean(sim_s$fixings[, 20] < 0)

# --- A2. Same ATM normal vol, different shifts: the shift sets the smile
smile <- do.call(rbind, lapply(c(0.015, 0.02, 0.03, 0.05), function(s) {
  Fm <- F_neg[20]; Te <- T_fix[20]; v <- normal_to_shifted_vol(vol_n, Fm, Te, s)
  K <- Fm + seq(-0.01, 0.01, by = 0.001); K <- K[K + s > 1e-4]
  data.frame(shift = s, K_bp = 1e4 * K, normal_vol_bp = 1e4 * vapply(K, function(k)
    implied_vol_bachelier(black_price(Fm + s, k + s, v, Te), Fm, k, Te), numeric(1)))
}))

res <- list(decay = decay, fit_power = fit_p, n_periods = nrow(st$errors), periods = st$periods,
            estr = fix, rfr_caplets = rfr_caplets, curve_date = ecb$date[last],
            neg_date = ecb$date[neg_day], F_neg = F_neg, lognormal_error = lognormal_error,
            shift = shift, vol_n = vol_n, neg_caplets = neg_caplets, neg_share = neg_share,
            swaption = data.frame(measure = c("terminal", "spot"), price_bp = 1e4 * c(sw_t$price, sw_s$price),
                                  se_bp = 1e4 * c(sw_t$se, sw_s$se)),
            smile = smile, n_paths = n_paths, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
saveRDS(res, "validation/results/rfr_shift.rds")
options(width = 160)
print(decay, digits = 3); cat("fitted power:", round(fit_p, 3), "over", nrow(st$errors), "periods\n")
print(rfr_caplets, digits = 4); cat("negative day:", format(res$neg_date), " lognormal:", lognormal_error, "\n")
print(neg_caplets, digits = 4); print(res$swaption); cat("share of 5y fixings < 0:", neg_share, "\n")
cat(sprintf("%.1f min\n", res$minutes))
