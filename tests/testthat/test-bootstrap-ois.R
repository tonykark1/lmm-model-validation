context("OIS bootstrapper")


test_that("day count basics", {
  d0 <- as.Date("2025-01-01"); d1 <- as.Date("2025-01-31")
  expect_equal(day_count_fraction(d0,d1,"ACT/360"), 30/360)
  expect_equal(day_count_fraction(d0,d1,"ACT/365F"), 30/365)
  expect_error(day_count_fraction(d1,d0,"ACT/360"))
  expect_error(day_count_fraction(d0,d1,"BAD"))
})

test_that("calendar utilities", {
  d <- as.Date("2025-01-04") # Saturday
  expect_true(is_weekend(d))
  expect_true(is_business_day(as.Date("2025-01-06")))
  expect_equal(adjust_following(as.Date("2025-01-04")), as.Date("2025-01-06"))
  expect_equal(advance_business_days(as.Date("2025-01-02"), 1L), as.Date("2025-01-03"))
  expect_equal(as.character(add_tenor(as.Date("2025-01-31"), "1M")),
               as.character(as.Date("2025-02-28"))) # clamp EOM
})

test_that("log-linear DF interpolation behaves", {
  dates <- as.Date(c("2025-01-03","2025-02-03","2025-03-03"))
  dfs <- c(1.0, 0.99, 0.98)
  q <- as.Date("2025-02-18")
  v <- interp_log_linear_df(dates, dfs, q)
  expect_true(v > 0.98 && v < 1.0)
  expect_error(interp_log_linear_df(rev(dates), dfs, q))
})

test_that("OIS bootstrap yields decreasing DFs and satisfies pricing identity", {
  quotes <- data.frame(
    tenor = c("1M","3M","6M","9M","1Y","2Y","3Y","5Y"),
    rate  = c(0.0280,0.0290,0.0305,0.0315,0.0320,0.0330,0.0340,0.0350)
  )
  val <- as.Date("2025-01-02")
  curve <- ois_bootstrap(quotes, val, fixed_leg_freq="1M", spot_lag=2L, check_noarb=TRUE)
  nodes <- curve$nodes
  # DFs must be decreasing (allow numerical epsilon)
  expect_true(all(diff(nodes$df) <= 1e-12))
  # Pricing identity per maturity (within tolerance)
  spot <- curve$meta$spot_date
  for (k in seq_len(nrow(quotes))) {
    T_k <- add_tenor(spot, quotes$tenor[k])
    # reconstruct schedule
    sched <- c(spot)
    cur <- spot
    repeat {
      nxt <- add_tenor(cur, "1M")
      if (nxt >= T_k) { sched <- c(sched, T_k); break }
      sched <- c(sched, nxt); cur <- nxt
    }
    alphas <- vapply(1:(length(sched)-1), function(j) day_count_fraction(sched[j], sched[j+1], "ACT/360"), numeric(1))
    dfs <- vapply(sched[-1], function(d) curve$interpolate(d), numeric(1))
    lhs <- quotes$rate[k] * sum(alphas * dfs)
    rhs <- 1 - curve$interpolate(T_k)
    expect_lt(abs(lhs - rhs), 1e-10)
  }
})
