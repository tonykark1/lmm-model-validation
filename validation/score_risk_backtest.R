# Score the risk backtest from the raw forecasts, without rerunning the simulations.
#   Rscript validation/score_risk_backtest.R gauss [200k_forecast_days]  -> risk_backtest.rds
#   Rscript validation/score_risk_backtest.R t                           -> risk_backtest_t.rds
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
} else stop("mode must be gauss or t")
