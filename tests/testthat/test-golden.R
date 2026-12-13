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

test_that("fixture handles arbitrary LAPACK signs without changing correlation", {
  x <- study_fixture()
  fl <- lmm_factor_loadings(build_correlation(x$T_fix, 0.1))
  ref <- golden_basis(fl)
  fl$B[, c(1, 3, 10, 20)] <- -fl$B[, c(1, 3, 10, 20)]
  expect_equal(golden_basis(fl)$B, ref$B, tolerance = 1e-13)
  expect_equal(tcrossprod(ref$B), fl$rho, tolerance = 1e-13)
})
