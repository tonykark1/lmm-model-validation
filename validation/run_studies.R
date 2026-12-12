# Monte Carlo validation studies -> validation/results/<name>.rds (read by the report and figures).
#
#   Rscript validation/run_studies.R report         [cores]  # ~2 min, feeds the report
#   Rscript validation/run_studies.R overnight      [cores]  # ~2 h, reference-grade numbers
#   Rscript validation/run_studies.R approximations [cores]  # Rebonato / HW2000 vs pooled MC, 4M paths per cell
#   Rscript validation/run_studies.R hedge          [cores]  # swaption delta-hedge backtest, ~2 min
#   Rscript validation/run_studies.R cross_model    [cores]  # HW1F tree vs LMM Bermudan, ~2 min
#   Rscript validation/run_studies.R corr_risk      [cores]  # Bermudan vs ECB-estimated correlation structures
#   Rscript validation/run_studies.R caplet_probe   [cores]  # fresh-seed check of the 3y caplet residual bias
#   Rscript validation/run_studies.R rfr_shift      [n_paths] # ESTR forward market model + negative rates, ~2 min
#
# Studies run independent seeded batches and keep only summaries (< ~1 GB per worker).
suppressMessages(library(rateslmm))
args <- commandArgs(trailingOnly = TRUE)
what <- if (length(args) >= 1) args[1] else "report"
num <- if (length(args) >= 2) as.integer(args[2]) else NA_integer_
cores <- if (is.na(num)) max(1L, parallel::detectCores(logical = FALSE) - 2L) else num
out_dir <- "validation/results"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
minutes <- function() as.numeric(difftime(Sys.time(), t0, units = "mins"))
save <- function(res, name) { attr(res, "elapsed_min") <- minutes(); saveRDS(res, file.path(out_dir, paste0(name, ".rds"))); res }
options(width = 160)

run_core <- function(size) {
  cfg <- list(
    report = list(conv_ns = c(500, 1000, 2000, 4000, 8000, 16000, 32000, 64000),
                  cov_seeds = 100L, cov_paths = 4000L, anti_paths = 8000L, anti_seeds = 8L,
                  ts_steps = c(1L, 2L, 4L, 8L), ts_paths = 40000L, ts_batches = 4L,
                  berm_paths = 20000L, berm_outer = 400L, berm_inner = 400L,
                  reb_batches = 0L),                       # figure 5 covers this at report size
    overnight = list(conv_ns = 1000 * 2^(0:10),           # up to ~1M paths (pooled 64k batches)
                     cov_seeds = 500L, cov_paths = 8000L, anti_paths = 40000L, anti_seeds = 40L,
                     ts_steps = c(1L, 2L, 4L, 8L, 16L, 32L), ts_paths = 40000L, ts_batches = 100L,
                     berm_paths = 100000L, berm_outer = 20000L, berm_inner = 2000L,
                     reb_batches = 100L)                    # 4M paths per cell, both accrual variants
  )[[size]]
  res <- list(meta = list(size = size, cores = cores, started = Sys.time(), R = R.version.string))
  out_file <- file.path(out_dir, paste0(size, ".rds"))
  step <- function(name, expr) {                         # timed; partial results survive an interruption
    t1 <- Sys.time(); message(sprintf("[%s] %s ...", format(t1, "%H:%M:%S"), name))
    res[[name]] <<- force(expr); saveRDS(res, out_file)
    message(sprintf("    done in %.1f min", as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  }
  step("convergence", {
    cv <- study_convergence(cfg$conv_ns[cfg$conv_ns <= 64000], cores = cores)
    for (n in cfg$conv_ns[cfg$conv_ns > 64000]) {
      k <- n / 64000
      parts <- do.call(rbind, lapply(seq_len(k), function(s) study_convergence(64000, seed = 100L + s)))
      cv <- rbind(cv, data.frame(n_paths = n, price = mean(parts$price), se = sqrt(sum(parts$se^2)) / k, black = parts$black[1]))
    }
    cv
  })
  step("coverage", study_coverage(cfg$cov_seeds, cfg$cov_paths, cores = cores))
  step("antithetic", study_antithetic(cfg$anti_paths, cfg$anti_seeds, cores = cores))
  step("timestep", study_timestep(cfg$ts_steps, n_paths = cfg$ts_paths, n_batches = cfg$ts_batches, cores = cores))
  step("bermudan", study_bermudan_bounds(n_paths = cfg$berm_paths, n_outer = cfg$berm_outer, n_inner = cfg$berm_inner, cores = cores))
  if (cfg$reb_batches > 0) step("rebonato", rbind(study_rebonato_gap(cfg$reb_batches, accrual = "act360", cores = cores),
                                                  study_rebonato_gap(cfg$reb_batches, accrual = "time", cores = cores)))
  res$meta$finished <- Sys.time(); saveRDS(res, out_file)
  message("saved ", out_file)
}

run_rfr_shift <- function(n_paths) {
  # C1. Real ESTR: how fast does the unknown part of a compounded rate decay?
  fix <- estr_fixings()
  st <- estr_accrual_study(fix, months = 3L)
  sd_bp <- apply(st$errors, 2, stats::sd) * 1e4
  decay <- data.frame(fraction = st$fractions, sd_bp = sd_bp, ratio = sd_bp / sd_bp[1],
                      fmm_linear = (1 - st$fractions)^1.5, no_decay = (1 - st$fractions)^0.5)
  fit_p <- stats::coef(stats::nls(ratio ~ (1 - fraction)^p, decay[decay$fraction < 1, ], start = list(p = 1)))[["p"]]
  # C2. RFR caplets on the latest ECB curve: Monte Carlo vs decayed-variance Black
  ecb <- ecb_yield_curves(); last <- nrow(ecb)
  F_now <- as.numeric(svensson_forwards(ecb[last, 2:7], n_fwd = 20L))
  N <- 20L; T_fix <- 0.25 * (0:(N - 1)); T_pay <- T_fix + 0.25; d <- rep(0.25, N); sig <- 0.2
  sim_r <- lmm_simulate(F_now, d, T_fix, T_pay, vol = rep(sig, N), beta = 0.3, n_paths = n_paths,
                        antithetic = TRUE, rate = "rfr", seed = 11L)
  rfr_caplets <- do.call(rbind, lapply(c(1L, 2L, 8L, 20L), function(i) {
    mc <- price_caplet_mc(sim_r, i, F_now[i]); bl <- price_caplet_black(sim_r, i, F_now[i], sig)
    data.frame(i = i, start = T_fix[i], end = T_pay[i], vol_eff = rfr_caplet_vol(sig, T_fix[i], T_pay[i]),
               mc_bp = 1e4 * mc$price, se_bp = 1e4 * mc$se, black_bp = 1e4 * bl, z = (mc$price - bl) / mc$se)
  }))
  # A1. Negative rates: the ECB curve on its most negative day
  front <- svensson_forwards(ecb[, 2:7], n_fwd = 20L)
  neg_day <- which.min(rowMeans(front)); F_neg <- as.numeric(front[neg_day, ])
  lognormal_error <- tryCatch({ lmm_simulate(F_neg, d, T_fix, T_pay, vol = rep(0.2, N), n_paths = 10L); "ran" },
                              error = function(e) conditionMessage(e))
  shift <- 0.03; vol_n <- 0.006                           # 60 bp normal ATM vol for every caplet
  sv <- vapply(seq_len(N), function(i) normal_to_shifted_vol(vol_n, F_neg[i], max(T_fix[i], 0.25), shift), numeric(1))
  sim_neg <- function(measure, seed) lmm_simulate(F_neg, d, T_fix, T_pay, vol = sv, beta = 0.3, n_paths = n_paths,
                                                  antithetic = TRUE, shift = shift, measure = measure, seed = seed)
  sim_s <- sim_neg("terminal", 12L); sim_sp <- sim_neg("spot", 13L)
  neg_caplets <- do.call(rbind, lapply(c(4L, 8L, 16L, 20L), function(i) do.call(rbind, lapply(c(-0.005, 0, 0.005), function(m) {
    K <- F_neg[i] + m; mc <- price_caplet_mc(sim_s, i, K); bl <- price_caplet_black(sim_s, i, K, sv[i])
    data.frame(i = i, expiry = T_fix[i], F_bp = 1e4 * F_neg[i], K_bp = 1e4 * K, mc_bp = 1e4 * mc$price,
               se_bp = 1e4 * mc$se, black_bp = 1e4 * bl, z = (mc$price - bl) / mc$se)
  }))))
  S0 <- lmm_swap_rate0(sim_s, 8, 20)$S0
  sw_t <- price_swaption_mc(sim_s, 8, 20, S0); sw_s <- price_swaption_mc(sim_sp, 8, 20, S0)
  # A2. Same ATM normal vol, different shifts: the shift sets the smile
  smile <- do.call(rbind, lapply(c(0.015, 0.02, 0.03, 0.05), function(s) {
    Fm <- F_neg[20]; Te <- T_fix[20]; v <- normal_to_shifted_vol(vol_n, Fm, Te, s)
    K <- Fm + seq(-0.01, 0.01, by = 0.001); K <- K[K + s > 1e-4]
    data.frame(shift = s, K_bp = 1e4 * K, normal_vol_bp = 1e4 * vapply(K, function(k)
      implied_vol_bachelier(black_price(Fm + s, k + s, v, Te), Fm, k, Te), numeric(1)))
  }))
  res <- list(decay = decay, fit_power = fit_p, n_periods = nrow(st$errors), periods = st$periods,
              estr = fix, rfr_caplets = rfr_caplets, curve_date = ecb$date[last],
              neg_date = ecb$date[neg_day], F_neg = F_neg, lognormal_error = lognormal_error,
              shift = shift, vol_n = vol_n, neg_caplets = neg_caplets, neg_share = mean(sim_s$fixings[, 20] < 0),
              swaption = data.frame(measure = c("terminal", "spot"), price_bp = 1e4 * c(sw_t$price, sw_s$price),
                                    se_bp = 1e4 * c(sw_t$se, sw_s$se)),
              smile = smile, n_paths = n_paths, minutes = minutes())
  saveRDS(res, file.path(out_dir, "rfr_shift.rds"))
  print(decay, digits = 3); cat("fitted power:", round(fit_p, 3), "over", nrow(st$errors), "periods\n")
  print(rfr_caplets, digits = 4); cat("negative day:", format(res$neg_date), " lognormal:", lognormal_error, "\n")
  print(neg_caplets, digits = 4); print(res$swaption); cat("share of 5y fixings < 0:", res$neg_share, "\n")
}

switch(what,
  report = , overnight = run_core(what),
  approximations = {
    res <- save(study_rebonato_gap(n_batches = 100L, accrual = "act360", cores = cores), "approximations")
    print(res[, c("expiry", "tenor", "diff_bp", "diff_hw_bp", "se_bp")], digits = 3)
    cat(sprintf("mean Rebonato - MC %.1f vol bp, mean HW2000 - MC %.1f vol bp\n", mean(res$diff_bp), mean(res$diff_hw_bp)))
  },
  hedge = {   # 2y x 3y ATM payer hedged with the forward swap, 1..256 rebalances a year, HW2000 vol +/- 3 pts
    res <- save(study_hedge(n_batches = 10L, n_paths = 20000L, freqs = 2^(0:8), steps_per_period = 64L, cores = cores), "hedge")
    for (v in names(res)) {
      cat(sprintf("\n== %s: MC price %.2f bp (se %.2f), MC vol %.4f, mean w %.5f\n", v, res[[v]]$price_bp,
                  res[[v]]$price_se_bp, res[[v]]$vol_mc, res[[v]]$w_mean))
      print(res[[v]]$table, digits = 3); print(res[[v]]$slope)
    }
  },
  corr_risk = print(save(study_corr_model_risk(n_paths = 200000L, cores = cores), "corr_model_risk")$rows, digits = 4),
  cross_model = {   # HW1F tree vs LMM (1 factor .. strongly decorrelated), fitted to the same co-terminal Europeans
    res <- save(study_cross_model(n_paths = 50000L, a_grid = c(0.001, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5),
                                  ab_betas = c(0, 0.1, 1), n_outer = 1000L, n_inner = 1000L, tree_spq = 32L, cores = cores), "cross_model")
    print(res$targets, digits = 4); cat("strike", res$strike, "\n"); str(res$hw)
    print(res$hw_sweep, digits = 4); print(res$lmm, digits = 4); print(res$bounds, digits = 4)
  },
  caplet_probe = {  # is the 0.044 bp 3y caplet residual (overnight run) discretisation or noise?
    res <- study_timestep(steps = c(1L, 4L, 16L), schemes = c("euler", "pc"), n_paths = 64000L,
                          n_batches = 16L, i = 12L, cores = cores)
    res$z <- res$bias_bp / res$se_bp
    print(save(res, "probe_caplet_bias"))
  },
  rfr_shift = run_rfr_shift(if (is.na(num)) 200000L else num),
  stop("unknown study: ", what))
cat(sprintf("%s: %.1f min\n", what, minutes()))
