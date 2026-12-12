context("Bermudan correlation model risk (ECB-estimated structures)")

test_that("every structure keeps the co-terminal Europeans and only moves the Bermudan", {
  r <- study_corr_model_risk(dates = as.Date("2024-12-31"), windows = 250L, n_paths = 40000L)$rows
  expect_equal(r$structure, c("one", "pca2", "pca3", "exp", "full"))
  expect_equal(r$rho_first_last[1], 1)
  expect_true(all(r$rho_first_last[-1] > 0.3 & r$rho_first_last[-1] < 0.9))
  eu <- as.matrix(r[, grep("^euro_", names(r))])
  se <- mean(r$berm_se_bp)                                     # European SEs are of the same size
  expect_lt(max(apply(eu, 2, function(x) diff(range(x)))), 8 * se)   # same Europeans within MC noise
  expect_true(all(r$berm_bp > r$max_euro_bp))
  expect_true(r$beta[4] > 0.05 && r$beta[4] < 0.3)
})
