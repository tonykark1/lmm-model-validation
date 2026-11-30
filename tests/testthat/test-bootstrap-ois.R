context("OIS bootstrapper")

ois_quotes <- function() read.csv(system.file("extdata", "ois_example.csv", package = "rateslmm"), stringsAsFactors = FALSE)

test_that("day count basics", {
  d0 <- as.Date("2025-01-01"); d1 <- as.Date("2025-01-31")
  expect_equal(day_count_fraction(d0, d1, "ACT/360"), 30/360)
  expect_equal(day_count_fraction(d0, d1, "ACT/365F"), 30/365)
  expect_equal(day_count_fraction(as.Date("2025-01-31"), as.Date("2025-02-28"), "30E/360"), 28/360)
  expect_error(day_count_fraction(d1, d0, "ACT/360"))
  expect_error(day_count_fraction(d0, d1, "BAD"))
})

test_that("calendar utilities", {
  expect_true(is_weekend(as.Date("2025-01-04")))
  expect_true(is_business_day(as.Date("2025-01-06")))
  expect_equal(adjust_following(as.Date("2025-01-04")), as.Date("2025-01-06"))
  expect_equal(advance_business_days(as.Date("2025-01-02"), 1L), as.Date("2025-01-03"))
  expect_equal(add_tenor(as.Date("2025-01-31"), "1M"), as.Date("2025-02-28"))
})

test_that("schedules are generated from the start date (no month-end drift)", {
  s <- make_schedule(as.Date("2025-01-31"), as.Date("2025-04-30"), "1M")
  expect_equal(s, as.Date(c("2025-01-31", "2025-02-28", "2025-03-31", "2025-04-30")))
  stub <- make_schedule(as.Date("2025-01-15"), as.Date("2025-03-01"), "1M")
  expect_equal(tail(stub, 1), as.Date("2025-03-01"))
  expect_true(inherits(s, "Date"))
})

test_that("log-linear DF interpolation: nodes, monotone, flat-forward extrapolation", {
  dates <- as.Date(c("2025-01-03", "2025-02-03", "2025-03-03"))
  dfs <- c(1.0, 0.99, 0.98)
  expect_equal(interp_log_linear_df(dates, dfs, dates), dfs)
  v <- interp_log_linear_df(dates, dfs, as.Date("2025-02-18"))
  expect_true(v > 0.98 && v < 0.99)
  expect_error(interp_log_linear_df(rev(dates), dfs, dates[2]))
  # beyond the last node the last forward is extended, so DF keeps falling
  far <- interp_log_linear_df(dates, dfs, as.Date(c("2025-04-03", "2025-05-03")))
  expect_true(all(diff(c(0.98, far)) < 0))
  t <- function(d) as.numeric(d - dates[1]) / 365
  f_last <- -(log(0.98) - log(0.99)) / (t(dates[3]) - t(dates[2]))
  f_ext <- -(log(far[1]) - log(0.98)) / (t(as.Date("2025-04-03")) - t(dates[3]))
  expect_equal(f_ext, f_last, tolerance = 1e-12)
})

test_that("V1: every OIS quote reprices to < 1e-6 bp on the final curve", {
  q <- ois_quotes()
  curve <- ois_bootstrap(q, as.Date("2025-01-02"), fixed_leg_freq = "1M", spot_lag = 2L)
  err_bp <- (vapply(q$tenor, curve$par_rate, numeric(1)) - q$rate) * 1e4
  expect_lt(max(abs(err_bp)), 1e-6)
})

test_that("V1: OIS par identity holds with an independently rebuilt schedule", {
  quotes <- data.frame(tenor = c("1M", "3M", "6M", "9M", "1Y", "2Y", "3Y", "5Y"),
                       rate  = c(0.0280, 0.0290, 0.0305, 0.0315, 0.0320, 0.0330, 0.0340, 0.0350))
  curve <- ois_bootstrap(quotes, as.Date("2025-01-02"), fixed_leg_freq = "1M", spot_lag = 2L)
  spot <- curve$meta$spot_date
  for (k in seq_len(nrow(quotes))) {
    T_k <- add_tenor(spot, quotes$tenor[k])
    sched <- list(spot); m <- 1L
    repeat {
      nxt <- add_tenor(spot, paste0(m, "M"))
      if (nxt >= T_k) break
      sched[[length(sched) + 1L]] <- nxt; m <- m + 1L
    }
    sched <- do.call(c, c(sched, list(T_k)))
    alphas <- as.numeric(diff(sched)) / 360
    lhs <- quotes$rate[k] * sum(alphas * curve$interpolate(sched[-1]))
    expect_lt(abs(lhs - (1 - curve$interpolate(T_k))), 1e-12)
  }
})

test_that("V1: OIS curve is arbitrage-free (DF decreasing, forwards positive)", {
  curve <- ois_bootstrap(ois_quotes(), as.Date("2025-01-02"), fixed_leg_freq = "1M", spot_lag = 2L)
  expect_true(all(diff(curve$nodes$df) < 0))
  grid <- seq(curve$meta$spot_date + 1, curve$meta$spot_date + 365 * 10, by = 7)
  df <- curve$interpolate(grid)
  expect_true(all(diff(df) < 0))
  expect_true(all(df > 0 & df < 1))
  expect_s3_class(curve, "discount_curve")
})

test_that("OIS bootstrap rejects bad input", {
  expect_error(ois_bootstrap(data.frame(tenor = "1Y", rate = 0.03), as.Date("2025-01-02")))
  expect_error(ois_bootstrap(data.frame(tenor = c("1Y", "12M"), rate = c(0.03, 0.03)), as.Date("2025-01-02")))
  # rates falling fast enough to make DFs rise must be flagged
  expect_error(ois_bootstrap(data.frame(tenor = c("1Y", "2Y"), rate = c(0.10, -0.05)), as.Date("2025-01-02")))
})
