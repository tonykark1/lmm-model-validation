# Score the risk backtest from the raw forecasts, without rerunning the simulations.
#   Rscript validation/score_risk_backtest.R gauss [200k_forecast_days]  -> risk_backtest.rds
#   Rscript validation/score_risk_backtest.R t                           -> risk_backtest_t.rds
#   Rscript validation/score_risk_backtest.R recal                       -> risk_recalibration.rds
# "t" pairs the Student-t forecasts with the Gaussian ones on common dates and books (needs both raw files).
suppressMessages(library(rateslmm))
out_dir <- "validation/results"
periods <- list(pre2014 = c("2007-01-01", "2013-12-31"), neg2014_2021 = c("2014-01-01", "2021-12-31"),
                post2022 = c("2022-01-01", "2030-01-01"))

score_gauss <- function(raw, high_path_days = 0L) {
  pnl <- raw$pnl
  summary <- risk_backtest_summary(pnl)
  by_period <- c(list(all = summary), lapply(periods, function(p) risk_backtest_summary(pnl, p[1], p[2])))
  dates <- sort(unique(pnl$date))
  if (is.na(high_path_days) || high_path_days < 0L || high_path_days > length(dates))
    stop("200k_forecast_days must be between zero and the number of forecast dates")
  path_schedule <- data.frame(from = min(dates), to = max(dates), days = length(dates), n_paths = raw$n_paths)
  sensitivity <- NULL
  if (high_path_days > 0L) {          # first days ran at 200k paths: how much do their verdicts move?
    early <- dates[seq_len(high_path_days)]; later <- dates[dates > max(early)]
    path_schedule <- data.frame(from = min(early), to = max(early), days = length(early), n_paths = 200000L)
    if (length(later)) path_schedule <- rbind(path_schedule, data.frame(from = min(later), to = max(later),
                                                                        days = length(later), n_paths = raw$n_paths))
    s <- risk_backtest_summary(pnl, to = max(early))
    s$delta_pp <- 100 * (s$exc99_sub - s$exc99) / s$n
    s$kupiec_sub_p <- mapply(function(k, n) backtest_kupiec(seq_len(n) <= k, 0.01)[["p_value"]], s$exc99_sub, s$n)
    sensitivity <- do.call(rbind, lapply(split(s, s$horizon), function(d) data.frame(
      horizon = d$horizon[1], comparisons = nrow(d), mean_abs_delta_pp = mean(abs(d$delta_pp)),
      max_abs_delta_pp = max(abs(d$delta_pp)), decisions_changed = sum((d$kupiec_p < 0.05) != (d$kupiec_sub_p < 0.05)))))
  }
  present <- pnl[pnl$corr == "full" & pnl$horizon == 1L & pnl$book == "pay10" & pnl$dist == "ln", ]
  availability <- do.call(rbind, lapply(split(present, present$vol), function(d) do.call(rbind, lapply(periods, function(p) {
    in_period <- d$date >= as.Date(p[1]) & d$date <= as.Date(p[2])
    data.frame(vol = d$vol[1], days = sum(in_period), valid = sum(in_period & !is.na(d$var99)))
  }))))
  availability$period <- rep(names(periods), times = length(unique(present$vol)))
  rolling <- pnl[pnl$corr == "full" & pnl$horizon == 1L & pnl$book == "pay10" &
                 ((pnl$vol == "hist250" & pnl$dist %in% c("ln", "sln")) | (pnl$vol == "ewma97" & pnl$dist == "sln")), ]
  rolling <- do.call(rbind, lapply(split(rolling, interaction(rolling$vol, rolling$dist, drop = TRUE)), function(d) {
    d <- d[order(d$date), ]
    count <- if (nrow(d) >= 250L) as.numeric(stats::filter(as.numeric(-d$realized > d$var99), rep(1, 250L), sides = 1L)) else NA_real_
    data.frame(date = d$date, vol = d$vol, dist = d$dist, count = count)
  }))
  list(summary = summary, by_period = by_period, diag = raw$diag, n_paths = raw$n_paths,
       hours = raw$hours, dates = range(dates), path_schedule = path_schedule,
       sensitivity = sensitivity, lognormal_availability = availability, rolling = rolling)
}

score_t <- function(g, tr) {
  g <- g[g$corr == "full" & g$vol %in% c("hist250", "ewma97") & g$dist %in% c("sln", "n"), ]
  g$shock <- "gauss"
  pnl <- rbind(g[, names(tr$pnl)], tr$pnl)
  all_periods <- c(list(all = c("2007-01-01", "2030-01-01")), periods)
  summ <- lapply(all_periods, function(p) risk_backtest_summary(pnl, p[1], p[2]))
  # paired daily FZ0 losses, sampled like the calibration summary (non-overlapping 10-day)
  dm_by_period <- lapply(all_periods, function(p) {
    sub <- pnl[pnl$date >= as.Date(p[1]) & pnl$date <= as.Date(p[2]), ]
    rows <- lapply(split(sub, with(sub, interaction(vol, dist, horizon, book, drop = TRUE))), function(d) {
      base <- d[d$shock == "gauss", ]; stopifnot(!anyDuplicated(base$date))
      base <- base[order(base$date), ]; h <- base$horizon[1]
      if (h > 1L) base <- base[seq(1L, nrow(base), by = h), ]
      gauss_score <- fz0_loss(-base$realized, base$var975, base$es975)
      do.call(rbind, lapply(c("t5", "t_est"), function(shock) {
        t <- d[d$shock == shock, ]; stopifnot(!anyDuplicated(t$date))
        t <- t[match(base$date, t$date), ]
        stopifnot(identical(t$date, base$date), isTRUE(all.equal(t$realized, base$realized)))
        t_score <- fz0_loss(-t$realized, t$var975, t$es975)
        stopifnot(all(is.finite(gauss_score)), all(is.finite(t_score)))
        cmp <- dm_test(t_score - gauss_score, lag = if (h > 1L) 2L else 5L)
        data.frame(vol = base$vol[1], dist = base$dist[1], horizon = h, book = base$book[1],
                   shock = shock, n = nrow(base), fz0_gauss = mean(gauss_score), fz0_t = mean(t_score),
                   dm_mean = cmp[["mean"]], dm_t = cmp[["t"]], dm_p = cmp[["p_value"]])
      }))
    })
    out <- do.call(rbind, rows); rownames(out) <- NULL; out
  })
  list(summary = summ, dm = dm_by_period$all, dm_by_period = dm_by_period,
       nu = tr$diag[tr$diag$shock == "t_est", c("date", "vol", "dist", "nu")], n_paths = tr$n_paths)
}

# Recalibrate the Gaussian forecasts from their own past errors (risk_recalibrate) and rescore.
# Shifted-lognormal and normal variants only: they forecast every day, so the rolling windows
# have no gaps. All methods are scored on the same days (those with a full 500-day window).
score_recal <- function(pnl, window = 500L, alt_window = 250L) {
  pnl <- pnl[pnl$dist %in% c("sln", "n"), ]; pnl$shock <- "gauss"
  methods <- list(raw = pnl, scale = risk_recalibrate(pnl, "scale", window),
                  conformal = risk_recalibrate(pnl, "conformal", window),
                  scale_alt = risk_recalibrate(pnl, "scale", alt_window),
                  conformal_alt = risk_recalibrate(pnl, "conformal", alt_window))
  keep <- !is.na(methods$scale$var99) & !is.na(methods$conformal$var99)
  methods <- lapply(methods, function(m) m[keep, ])
  all_periods <- c(list(all = c("2007-01-01", "2030-01-01")), periods)
  summ <- lapply(all_periods, function(p) do.call(rbind, lapply(names(methods), function(nm) {
    s <- risk_backtest_summary(methods[[nm]], p[1], p[2]); if (is.null(s)) return(NULL); s$method <- nm; s })))
  key <- function(d) interaction(d$vol, d$dist, d$corr, d$horizon, d$book, drop = TRUE)
  raw <- split(methods$raw, key(methods$raw))
  dm <- do.call(rbind, lapply(setdiff(names(methods), "raw"), function(nm) {
    rec <- split(methods[[nm]], key(methods[[nm]]))
    do.call(rbind, lapply(names(raw), function(k) {
      a <- raw[[k]][order(raw[[k]]$date), ]; b <- rec[[k]][order(rec[[k]]$date), ]
      stopifnot(identical(a$date, b$date)); h <- a$horizon[1]
      if (h > 1L) { i <- seq(1L, nrow(a), by = h); a <- a[i, ]; b <- b[i, ] }
      sa <- fz0_loss(-a$realized, a$var975, a$es975); sb <- fz0_loss(-b$realized, b$var975, b$es975)
      cmp <- dm_test(sb - sa, lag = if (h > 1L) 2L else 5L)
      data.frame(method = nm, vol = a$vol[1], dist = a$dist[1], corr = a$corr[1], horizon = h, book = a$book[1],
                 n = nrow(a), fz0_raw = mean(sa), fz0_recal = mean(sb), dm_t = cmp[["t"]], dm_p = cmp[["p_value"]])
    }))
  }))
  dm$dm_p_holm <- ave(dm$dm_p, dm$method, dm$horizon, FUN = function(p) stats::p.adjust(p, "holm"))
  sel <- function(m) m[m$vol == "hist250" & m$dist == "sln" & m$corr == "full" & m$horizon == 1L & m$book == "pay10",
                       c("date", "factor")]
  factors <- merge(setNames(sel(methods$scale), c("date", "scale")), setNames(sel(methods$conformal), c("date", "conformal")))
  list(summary = summ, dm = dm, factors = factors, window = window, alt_window = alt_window,
       dates = range(methods$raw$date), days = length(unique(methods$raw$date)))
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "gauss"
options(width = 220)
if (mode == "gauss") {
  result <- score_gauss(readRDS(file.path(out_dir, "risk_backtest_raw.rds")), if (length(args) >= 2) as.integer(args[2]) else 0L)
  saveRDS(result, file.path(out_dir, "risk_backtest.rds"))
  s <- result$summary
  print(result$path_schedule, row.names = FALSE); print(result$sensitivity, row.names = FALSE)
  print(result$lognormal_availability, row.names = FALSE)
  cat("\n1-day, 99% VaR:\n")
  print(s[s$horizon == 1, c("vol", "dist", "corr", "book", "n", "coverage", "exc99", "rate99", "kupiec_p", "christ_p", "es_z2", "berk_p", "red_share")], digits = 3)
  cat("\n10-day (non-overlapping):\n")
  print(s[s$horizon == 10, c("vol", "dist", "corr", "book", "n", "exc99", "rate99", "kupiec_p", "es_z2", "berk_p")], digits = 3)
} else if (mode == "t") {
  result <- score_t(readRDS(file.path(out_dir, "risk_backtest_raw.rds"))$pnl, readRDS(file.path(out_dir, "risk_backtest_t_raw.rds")))
  saveRDS(result, file.path(out_dir, "risk_backtest_t.rds"))
  s <- result$summary$all
  cat("1-day 99% VaR breach rates and ES diagnostics, full period:\n")
  print(s[s$horizon == 1, c("vol", "dist", "shock", "book", "n", "exc99", "rate99", "kupiec_p",
                           "christ_p", "es_z2", "berk_p", "red_share", "fz0")], digits = 3, row.names = FALSE)
  cat("\nPaired FZ0 Diebold-Mariano, t minus Gaussian (negative = t better):\n")
  print(result$dm, digits = 3, row.names = FALSE)
  cat("\nFitted nu:\n"); print(tapply(result$nu$nu, result$nu$vol, summary))
} else if (mode == "recal") {
  result <- score_recal(readRDS(file.path(out_dir, "risk_backtest_raw.rds"))$pnl)
  saveRDS(result, file.path(out_dir, "risk_recalibration.rds"))
  s <- result$summary$all
  cat(sprintf("%d forecast dates, %s to %s\n", result$days, result$dates[1], result$dates[2]))
  print(do.call(rbind, lapply(split(s, interaction(s$method, s$horizon, drop = TRUE)), function(d) data.frame(
    method = d$method[1], horizon = d$horizon[1], n = nrow(d), breach_lo = min(d$rate99), breach_mean = mean(d$rate99),
    breach_hi = max(d$rate99), kupiec_rej = sum(d$kupiec_p < 0.05), christ_rej = sum(d$christ_p < 0.05),
    es_z2 = median(d$es_z2), red = mean(d$red_share), fz0 = mean(d$fz0)))), digits = 3, row.names = FALSE)
  dm <- result$dm
  print(do.call(rbind, lapply(split(dm, interaction(dm$method, dm$horizon, drop = TRUE)), function(d) data.frame(
    method = d$method[1], horizon = d$horizon[1], pairs = nrow(d), better = sum(d$fz0_recal < d$fz0_raw),
    sig_better = sum(d$dm_t < 0 & d$dm_p_holm < 0.05), sig_worse = sum(d$dm_t > 0 & d$dm_p_holm < 0.05)))), row.names = FALSE)
  print(summary(result$factors[, -1]))
} else stop("mode must be gauss, t or recal")
