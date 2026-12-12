context("Golden results: refactors must not change numbers")

source(test_path("fixtures", "golden_cases.R"), local = TRUE)
golden <- readRDS(test_path("fixtures", "golden.rds"))
now <- golden_cases()

test_that("every golden case is still computed", {
  expect_setequal(names(now), names(golden))
})

for (nm in names(golden)) {
  test_that(paste("unchanged:", nm), {
    expect_equal(now[[nm]], golden[[nm]], tolerance = 1e-10)
  })
}
