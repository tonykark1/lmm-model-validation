#' Monte Carlo validation studies
#'
#' Each study runs independent batches (one lmm_simulate call per batch, its
#' own seed) and keeps only summary numbers, so memory stays bounded and the
#' same code runs at "report" size in minutes or at "overnight" size for
#' hours. Batches can run in parallel on a PSOCK cluster (`cores` > 1).
#' @name studies
NULL

#' Standard study setup: 5y quarterly LMM, humped abcd vols, beta = 0.1
#' @param N number of quarterly forwards
#' @export
study_fixture <- function(N = 20L) {
  T_fix <- 0.25 * seq_len(N)
  p <- c(0.03, 0.4, 1.2, 0.14)
  list(F0 = 0.025 + 0.0005 * seq_len(N), deltas = rep(0.25, N), T_fix = T_fix, T_pay = T_fix + 0.25,
       vol = lmm_abcd_vol_fun(p, T_fix), abcd = p, beta = 0.1, P0_fix1 = exp(-0.025 * 0.25))
}

# exact Black vol of caplet i under the fixture (integrated abcd variance)
.study_caplet_vol <- function(fx, i) abcd_caplet_vol(fx$T_fix[i], fx$abcd)

.study_sim <- function(fx, n_paths, seed, ...) {
  lmm_simulate(fx$F0, fx$deltas, fx$T_fix, fx$T_pay, vol = fx$vol, beta = fx$beta,
               n_paths = n_paths, P0_fix1 = fx$P0_fix1, seed = seed, ...)
}

# evaluate every argument in the study's frame, so closures sent to PSOCK
# workers carry values, not promises that point at the caller's variables
.force_all <- function(env) for (nm in ls(env, all.names = TRUE)) get(nm, envir = env)

#' Rebonato vs Monte Carlo on the curve-based tenor, with an accrual switch
#'
#' Pools independent 40k-path runs over an expiry x tenor grid of ATM
#' swaptions. With `accrual = "time"` the ACT/360 accruals are replaced by
#' the ACT/365 period lengths T_pay - T_fix, to test whether the day-count
#' mismatch explains the gap seen in figure 5.
#' @param n_batches independent 40k-path runs to pool
#' @param n_paths paths per run
#' @param expiries,tenors grid in years
#' @param accrual "act360" (as bootstrapped) or "time" (ACT/365 period lengths)
#' @param steps_per_period time steps per period
#' @param beta correlation decay
#' @param cores worker processes
#' @return data.frame(expiry, tenor, rebonato, hw2000, mc, diff_bp (Rebonato - MC),
#'   diff_hw_bp (Hull-White 2000 - MC), se_bp, accrual)
#' @export
study_rebonato_gap <- function(n_batches = 4L, n_paths = 40000L, expiries = 1:5, tenors = 1:5,
                               accrual = c("act360", "time"), steps_per_period = 2L, beta = 0.1, cores = 1L) {
  accrual <- match.arg(accrual)
  .force_all(environment())
  ext <- function(f) utils::read.csv(system.file("extdata", f, package = "rateslmm"))
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ext("ois_example.csv"), val)
  proj <- projection_curve_bootstrap(disc, val, deposits = ext("deposits_3m.csv"), swaps = ext("swaps_3m.csv"))
  tn <- tenor_from_projection(proj$forwards, val)
  if (accrual == "time") tn$deltas <- tn$T_pay - tn$T_fix
  st <- strip_caplet_vols(tn, disc$interpolate(tn$ends), ext("cap_vols_illustrative.csv"))
  cal <- calibrate_abcd(tn$T_fix, st$vol)
  k <- ifelse(is.na(cal$k), 1, cal$k)
  vf <- lmm_abcd_vol_fun(cal$par, tn$T_fix, k)
  rho <- build_correlation(tn$T_fix, beta)
  grid <- expand.grid(expiry = expiries, tenor = tenors)
  grid$a <- vapply(grid$expiry, function(E) which.min(abs(tn$T_fix - E)), integer(1))
  grid$b <- grid$a + as.integer(grid$tenor * 4) - 1L
  grid <- grid[grid$b <= length(tn$F0), ]
  runs <- .study_map(seq_len(n_batches), function(r) {
    sim <- lmm_simulate(tn$F0, tn$deltas, tn$T_fix, tn$T_pay, vol = vf, rho = rho, n_paths = n_paths,
                        steps_per_period = steps_per_period, antithetic = TRUE, seed = 7000L + r)
    t(vapply(seq_len(nrow(grid)), function(g) {
      leg <- lmm_fixed_leg(grid$a[g], grid$b[g], tn$deltas, 4L)
      mc <- price_swaption_mc(sim, grid$a[g], grid$b[g], lmm_swap_rate0(sim, grid$a[g], grid$b[g], leg$idx, leg$tau)$S0, leg$idx, leg$tau)
      c(mc$price, mc$se^2)
    }, numeric(2)))
  }, cores)
  P <- Reduce(`+`, runs) / n_batches               # mean price, mean se^2
  out <- grid[, c("expiry", "tenor")]
  for (g in seq_len(nrow(grid))) {
    leg <- lmm_fixed_leg(grid$a[g], grid$b[g], tn$deltas, 4L)
    reb <- rebonato_swaption_vol(tn, grid$a[g], grid$b[g], vf, rho, leg$idx, leg$tau)
    Ta <- tn$T_fix[grid$a[g]]
    mv <- implied_vol_black(P[g, 1], reb$A0, reb$S0, reb$S0, Ta)
    vega <- reb$A0 * reb$S0 * sqrt(Ta) * stats::dnorm(0.5 * mv * sqrt(Ta))
    hw <- swaption_vol_hw2000(tn, grid$a[g], grid$b[g], vf, rho, leg$idx, leg$tau)
    out$rebonato[g] <- reb$vol; out$hw2000[g] <- hw$vol; out$mc[g] <- mv
    out$diff_bp[g] <- (reb$vol - mv) * 1e4
    out$diff_hw_bp[g] <- (hw$vol - mv) * 1e4
    out$se_bp[g] <- sqrt(P[g, 2] / n_batches) / vega * 1e4
  }
  out$accrual <- accrual
  out
}

#' Bermudan lower and upper bounds (LSM + Andersen-Broadie)
#'
#' 5y Bermudan payer, annual exercise from 1y into the co-terminal swap,
#' ATM strike. In-sample LSM fits the policy; fresh paths give an
#' out-of-sample lower bound; outer/inner nested paths give the upper bound.
#' Outer paths are split into chunks across cores.
#' @param n_paths paths for the regression and for the lower bound
#' @param n_outer,n_inner nested simulation sizes (n_inner = 0 skips the upper bound)
#' @param cores worker processes
#' @param fx setup from study_fixture()
#' @return list(table = data.frame of estimates, european_max)
#' @export
study_bermudan_bounds <- function(n_paths = 20000L, n_outer = 200L, n_inner = 200L, cores = 1L,
                                  fx = study_fixture()) {
  .force_all(environment())
  ex <- c(5L, 9L, 13L, 17L); b <- 20L; m <- 4L
  fit_sim <- .study_sim(fx, n_paths, 9001L, antithetic = TRUE, steps_per_period = 2L)
  leg <- lmm_fixed_leg(5L, b, fx$deltas, m)
  K <- lmm_swap_rate0(fit_sim, 5L, b, leg$idx, leg$tau)$S0
  ins <- price_bermudan_lsm(fit_sim, ex, b, K, m)
  rm(fit_sim); invisible(gc())
  oos_sim <- .study_sim(fx, n_paths, 9002L, antithetic = TRUE, steps_per_period = 2L)
  oos <- price_bermudan_lsm(oos_sim, ex, b, K, m, policy = ins$policy)
  euro <- vapply(ex, function(e) { l <- lmm_fixed_leg(e, b, fx$deltas, m)
    price_swaption_mc(oos_sim, e, b, K, l$idx, l$tau)$price }, numeric(1))
  rm(oos_sim); invisible(gc())
  tab <- data.frame(estimate = c("LSM in-sample", "LSM out-of-sample (lower bound)", "max co-terminal European"),
                    price_bp = c(ins$price, oos$price, max(euro)) * 1e4,
                    se_bp = c(ins$se, oos$se, NA) * 1e4)
  if (n_inner > 0) {
    chunks <- split(seq_len(n_outer), rep_len(seq_len(max(1L, cores)), n_outer))
    parts <- .study_map(seq_along(chunks), function(ci) {
      outer <- .study_sim(fx, length(chunks[[ci]]), 9100L + ci, antithetic = FALSE, steps_per_period = 2L)
      bermudan_upper_bound_ab(outer, ins$policy, oos$price, n_outer = length(chunks[[ci]]),
                              n_inner = n_inner, vol = fx$vol, seed = ci)
    }, cores)
    g <- unlist(lapply(parts, `[[`, "gaps_deflated")); N0 <- parts[[1]]$N0
    gap <- mean(g) * N0; gap_se <- stats::sd(g) / sqrt(length(g)) * N0
    tab <- rbind(tab, data.frame(estimate = c("duality gap", "Andersen-Broadie upper bound"),
                                 price_bp = c(gap, oos$price + gap) * 1e4,
                                 se_bp = c(gap_se, sqrt(oos$se^2 + gap_se^2)) * 1e4))
  }
  list(table = tab, strike = K, n_paths = n_paths, n_outer = n_outer, n_inner = n_inner)
}

.study_map <- function(X, FUN, cores) {
  if (cores <= 1L) return(lapply(X, FUN))
  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, suppressMessages(library(rateslmm)))
  parallel::parLapply(cl, X, FUN)
}

#' Price and standard error of an ATM caplet against path count
#' @param ns path counts
#' @param i caplet index
#' @param seed RNG seed
#' @param cores worker processes (1 = sequential)
#' @param fx setup from study_fixture()
#' @return data.frame(n_paths, price, se, black)
#' @export
study_convergence <- function(ns = c(500, 1000, 2000, 4000, 8000, 16000, 32000),
                              i = 12L, seed = 1L, cores = 1L, fx = study_fixture()) {
  .force_all(environment())
  rows <- .study_map(ns, function(n) {
    sim <- .study_sim(fx, n, seed, antithetic = TRUE, keep_snapshots = TRUE)
    mc <- price_caplet_mc(sim, i, fx$F0[i])
    data.frame(n_paths = n, price = mc$price, se = mc$se,
               black = price_caplet_black(sim, i, fx$F0[i], .study_caplet_vol(fx, i)))
  }, cores)
  do.call(rbind, rows)
}

#' Coverage of the 95\% interval over independent seeds
#'
#' For several caplets, the share of seeds whose interval price +/- 1.96 SE
#' contains the Black price (exact for caplets up to time discretisation).
#' @param n_seeds number of independent seeds
#' @param n_paths paths per seed
#' @param caplets caplet indices
#' @param steps_per_period time steps per period
#' @param cores worker processes
#' @param fx setup from study_fixture()
#' @return list(z = seeds x caplets matrix of (MC - Black)/SE, coverage, ks_p)
#' @export
study_coverage <- function(n_seeds = 50L, n_paths = 4000L, caplets = c(4L, 12L, 20L),
                           steps_per_period = 4L, cores = 1L, fx = study_fixture()) {
  .force_all(environment())
  rows <- .study_map(seq_len(n_seeds), function(s) {
    sim <- .study_sim(fx, n_paths, 1000L + s, antithetic = TRUE, steps_per_period = steps_per_period)
    vapply(caplets, function(i) {
      mc <- price_caplet_mc(sim, i, fx$F0[i])
      (mc$price - price_caplet_black(sim, i, fx$F0[i], .study_caplet_vol(fx, i))) / mc$se
    }, numeric(1))
  }, cores)
  z <- do.call(rbind, rows); colnames(z) <- paste0("caplet_", caplets)
  list(z = z, coverage = colMeans(abs(z) < 1.96),
       ks_p = apply(z, 2, function(v) suppressWarnings(stats::ks.test(v, "pnorm")$p.value)))
}

#' Variance reduction from antithetic variates
#'
#' Same total number of normal draws: plain MC with n paths vs antithetic with
#' n/2 pairs. Ratio > 1 means antithetics help.
#' @param n_paths paths per run
#' @param n_seeds number of seeds
#' @param cores worker processes
#' @param fx setup from study_fixture()
#' @return data.frame(instrument, var_plain, var_anti, ratio)
#' @export
study_antithetic <- function(n_paths = 8000L, n_seeds = 5L, cores = 1L, fx = study_fixture()) {
  .force_all(environment())
  rows <- .study_map(seq_len(n_seeds), function(s) {
    a <- .study_sim(fx, n_paths, 2000L + s, antithetic = FALSE)
    b <- .study_sim(fx, n_paths, 3000L + s, antithetic = TRUE)
    K <- lmm_swap_rate0(a, 8L, 20L)$S0
    c(cap_plain = price_caplet_mc(a, 12L, fx$F0[12])$se^2, cap_anti = price_caplet_mc(b, 12L, fx$F0[12])$se^2,
      swp_plain = price_swaption_mc(a, 8L, 20L, K)$se^2, swp_anti = price_swaption_mc(b, 8L, 20L, K)$se^2)
  }, cores)
  v <- colMeans(do.call(rbind, rows))
  data.frame(instrument = c("caplet 3y", "swaption 2x3"),
             var_plain = v[c("cap_plain", "swp_plain")], var_anti = v[c("cap_anti", "swp_anti")],
             ratio = v[c("cap_plain", "swp_plain")] / v[c("cap_anti", "swp_anti")], row.names = NULL)
}

#' Time-discretisation bias: Euler vs predictor-corrector
#'
#' Long-dated caplets under the terminal measure carry the full drift, so
#' their bias against Black isolates the discretisation error. Batches are
#' pooled per (scheme, steps); the bias is reported with its pooled SE.
#' @param steps steps per period to compare
#' @param schemes discretisation schemes
#' @param n_paths paths per batch
#' @param n_batches batches per (scheme, steps)
#' @param i caplet index
#' @param cores worker processes
#' @param fx setup from study_fixture()
#' @return data.frame(scheme, steps_per_period, dt, bias_bp, se_bp)
#' @export
study_timestep <- function(steps = c(1L, 2L, 4L, 8L), schemes = c("euler", "pc"), n_paths = 20000L,
                           n_batches = 2L, i = 4L, cores = 1L, fx = study_fixture()) {
  .force_all(environment())
  grid <- expand.grid(scheme = schemes, steps = steps, batch = seq_len(n_batches), stringsAsFactors = FALSE)
  rows <- .study_map(seq_len(nrow(grid)), function(r) {
    g <- grid[r, ]
    sim <- .study_sim(fx, n_paths, 5000L + g$batch, antithetic = TRUE, steps_per_period = g$steps,
                      scheme = g$scheme, measure = "terminal", keep_snapshots = TRUE)
    mc <- price_caplet_mc(sim, i, fx$F0[i])
    data.frame(scheme = g$scheme, steps = g$steps, diff = mc$price - price_caplet_black(sim, i, fx$F0[i], .study_caplet_vol(fx, i)),
               se2 = mc$se^2)
  }, cores)
  d <- do.call(rbind, rows)
  agg <- stats::aggregate(cbind(diff, se2) ~ scheme + steps, d, function(v) c(m = mean(v), n = length(v)))
  out <- data.frame(scheme = agg$scheme, steps_per_period = agg$steps, dt = 0.25 / agg$steps,
                    bias_bp = agg$diff[, "m"] * 1e4, se_bp = sqrt(agg$se2[, "m"] / agg$se2[, "n"]) * 1e4)
  out[order(out$scheme, out$steps_per_period), ]
}

#' Swaption delta-hedge study (roadmap E2)
#'
#' Sells the 2y x 3y ATM payer swaption (annual fixed leg) of the standard
#' fixture and delta-hedges it at the Hull-White 2000 vol and at that vol
#' shifted by `shifts`, for each rebalancing frequency. Runs `n_batches`
#' independent simulations per vol setup and pools them.
#' @param n_batches independent runs per vol setup
#' @param n_paths paths per run
#' @param freqs rebalancing frequencies per year
#' @param steps_per_period time steps per quarterly period (must put every
#'   rebalancing date on the grid)
#' @param shifts hedge-vol shifts from the Hull-White 2000 vol
#' @param vols named list of vol setups: "abcd" (fixture, humped) and/or "flat" (20 percent)
#' @param cores worker processes
#' @param fx setup from study_fixture()
#' @return named list (one per vol setup) of hedge_summary() results
#' @export
study_hedge <- function(n_batches = 4L, n_paths = 20000L, freqs = c(1, 2, 4, 8, 16, 32, 64),
                        steps_per_period = 16L, shifts = c(-0.03, 0, 0.03), vols = c("abcd", "flat"),
                        cores = 1L, fx = study_fixture()) {
  .force_all(environment())
  rho <- build_correlation(fx$T_fix, fx$beta)
  out <- list()
  for (v in vols) {
    vol <- if (v == "abcd") fx$vol else rep(0.2, length(fx$F0))
    leg <- lmm_fixed_leg(8L, 19L, fx$deltas, 4L)
    hv <- swaption_vol_hw2000(fx, 8L, 19L, vol, rho, leg$idx, leg$tau, fx$P0_fix1)$vol + shifts
    runs <- .study_map(seq_len(n_batches), function(s) {
      hedge_swaption_backtest(fx, 8L, 19L, 4L, vol, rho, hedge_vols = hv, freqs = freqs, n_paths = n_paths,
                              steps_per_period = steps_per_period, P0_fix1 = fx$P0_fix1, seed = 7000L + s)
    }, cores)
    out[[v]] <- hedge_summary(runs)
  }
  out
}
