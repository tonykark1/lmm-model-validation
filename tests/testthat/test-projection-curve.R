context("Projection curve (multi-curve)")

setup_curves <- function(float_freq = "3M") {
  ext <- function(f) read.csv(system.file("extdata", f, package = "rateslmm"), stringsAsFactors = FALSE)
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ext("ois_example.csv"), valuation_date = val, fixed_leg_freq = "1M", spot_lag = 2L)
  dep <- ext(sprintf("deposits_%s.csv", tolower(float_freq)))
  swp <- ext(sprintf("swaps_%s.csv", tolower(float_freq)))
  proj <- projection_curve_bootstrap(disc, valuation_date = val, float_freq = float_freq, float_dcc = "ACT/360",
                                     deposits = dep, swaps = swp, fixed_leg_freq = "1Y", fixed_leg_dcc = "30E/360",
                                     spot_lag = 2L)
  list(disc = disc, proj = proj, dep = dep, swp = swp)
}

for (ff in c("3M", "6M")) {
  test_that(sprintf("V1: %s projection curve reprices every swap and deposit", ff), {
    x <- setup_curves(ff)
    spot <- x$proj$meta$spot_date
    mats <- do.call(c, lapply(x$swp$tenor, function(t) add_tenor(spot, t)))
    model <- vapply(seq_along(mats), function(i) x$proj$par_swap(mats[i]), numeric(1))
    expect_lt(max(abs(model - x$swp$rate)) * 1e4, 1e-6)
    fw <- x$proj$forwards
    i <- which(fw$end == add_tenor(spot, x$dep$tenor[1]))
    expect_equal(fw$F[i], x$dep$rate[1], tolerance = 1e-14)
  })

  test_that(sprintf("V1: %s forwards are positive, contiguous and flat between pillars", ff), {
    x <- setup_curves(ff)
    fw <- x$proj$forwards
    expect_true(all(is.finite(fw$F)) && all(fw$F > 0))
    expect_equal(fw$start[-1], fw$end[-nrow(fw)])
    spot <- x$proj$meta$spot_date
    pillars <- c(spot, do.call(c, lapply(c(x$dep$tenor, x$swp$tenor), function(t) add_tenor(spot, t))))
    seg <- findInterval(as.numeric(fw$end), as.numeric(pillars), left.open = TRUE)
    spread <- tapply(fw$F, seg, function(v) diff(range(v)))
    expect_true(all(spread < 1e-15))
  })
}

test_that("projection bootstrap rejects swaps inside the deposit region", {
  x <- setup_curves("3M")
  expect_error(projection_curve_bootstrap(x$disc, as.Date("2025-01-02"),
                                          deposits = data.frame(tenor = "1Y", rate = 0.03),
                                          swaps = data.frame(tenor = "6M", rate = 0.03)))
})
