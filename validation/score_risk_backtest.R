# Score the Gaussian backtest without rerunning the simulations.
# Rscript validation/score_risk_backtest.R [200k_forecast_days]
score_risk_backtest <- function(raw, high_path_days = 0L) {
  periods <- list(pre2014 = c("2007-01-01", "2013-12-31"),
                  neg2014_2021 = c("2014-01-01", "2021-12-31"),
                  post2022 = c("2022-01-01", "2030-01-01"))
  pnl <- raw$pnl
  summary <- risk_backtest_summary(pnl)
  by_period <- c(list(all = summary), lapply(periods, function(p) risk_backtest_summary(pnl, p[1], p[2])))
  dates <- sort(unique(pnl$date))
  if (is.na(high_path_days) || high_path_days < 0L || high_path_days > length(dates)) {
    stop("200k_forecast_days must be between zero and the number of forecast dates")
  }
  path_schedule <- data.frame(
    from = min(dates), to = max(dates), days = length(dates), n_paths = raw$n_paths
  )
  sensitivity <- NULL
  if (high_path_days > 0L) {
    early <- dates[seq_len(high_path_days)]
    path_schedule <- data.frame(from = min(early), to = max(early), days = length(early), n_paths = 200000L)
    later <- dates[dates > max(early)]
    if (length(later)) {
      path_schedule <- rbind(path_schedule, data.frame(from = min(later), to = max(later),
                                                      days = length(later), n_paths = raw$n_paths))
    }
    s <- risk_backtest_summary(pnl, to = max(early))
    s$delta_pp <- 100 * (s$exc99_sub - s$exc99) / s$n
    s$kupiec_sub_p <- mapply(function(k, n) backtest_kupiec(seq_len(n) <= k, 0.01)[["p_value"]],
                            s$exc99_sub, s$n)
    sensitivity <- do.call(rbind, lapply(split(s, s$horizon), function(d) {
      data.frame(horizon = d$horizon[1], comparisons = nrow(d),
                 mean_abs_delta_pp = mean(abs(d$delta_pp)), max_abs_delta_pp = max(abs(d$delta_pp)),
                 decisions_changed = sum((d$kupiec_p < 0.05) != (d$kupiec_sub_p < 0.05)))
    }))
  }
  present <- pnl[pnl$corr == "full" & pnl$horizon == 1L & pnl$book == "pay10", ]
  present <- present[present$dist == "ln", ]
  availability <- do.call(rbind, lapply(split(present, present$vol), function(d) {
    do.call(rbind, lapply(periods, function(p) {
      in_period <- d$date >= as.Date(p[1]) & d$date <= as.Date(p[2])
      data.frame(vol = d$vol[1], days = sum(in_period), valid = sum(in_period & !is.na(d$var99)))
    }))
  }))
  availability$period <- rep(names(periods), times = length(unique(present$vol)))

  rolling <- pnl[pnl$corr == "full" & pnl$horizon == 1L & pnl$book == "pay10" &
                 ((pnl$vol == "hist250" & pnl$dist %in% c("ln", "sln")) |
                    (pnl$vol == "ewma97" & pnl$dist == "sln")), ]
  rolling <- do.call(rbind, lapply(split(rolling, interaction(rolling$vol, rolling$dist, drop = TRUE)), function(d) {
    d <- d[order(d$date), ]
    exceptions <- as.numeric(-d$realized > d$var99)
    count <- rep(NA_real_, nrow(d))
    if (nrow(d) >= 250L) count <- as.numeric(stats::filter(exceptions, rep(1, 250L), sides = 1L))
    data.frame(date = d$date, vol = d$vol, dist = d$dist, count = count)
  }))

  list(summary = summary, by_period = by_period, diag = raw$diag, n_paths = raw$n_paths,
       hours = raw$hours, dates = range(dates), path_schedule = path_schedule,
       sensitivity = sensitivity, lognormal_availability = availability, rolling = rolling)
}

if (sys.nframe() == 0L) {
  suppressMessages(library(rateslmm))
  args <- commandArgs(trailingOnly = TRUE)
  high_path_days <- if (length(args)) as.integer(args[1]) else 0L
  out_dir <- "validation/results"
  raw <- readRDS(file.path(out_dir, "risk_backtest_raw.rds"))
  result <- score_risk_backtest(raw, high_path_days)
  saveRDS(result, file.path(out_dir, "risk_backtest.rds"))
  print(result$path_schedule, row.names = FALSE)
  print(result$sensitivity, row.names = FALSE)
  print(result$lognormal_availability, row.names = FALSE)
}
