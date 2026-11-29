context("Risk & Greeks")


test_that("Black caplet Greeks match finite differences", {
  F <- 0.035; K <- 0.035; vol <- 0.20; tau <- 2.0; DF <- exp(-0.03*tau); delta <- 0.5
  g <- caplet_black_price_greeks(F,K,vol,tau,DF,delta)
  # FD for delta wrt F
  eps <- 1e-6
  price_fun <- function(x) caplet_black_price_greeks(x,K,vol,tau,DF,delta)$price
  d_fd <- fd_central(price_fun, F, eps)
  expect_lt(abs(d_fd - g$delta_F), 1e-6)
  # FD for vega wrt vol
  price_fun2 <- function(v) caplet_black_price_greeks(F,K,v,tau,DF,delta)$price
  v_fd <- fd_central(price_fun2, vol, 1e-6)
  expect_lt(abs(v_fd - g$vega), 1e-6)
})

test_that("Black swaption Greeks match finite differences", {
  A <- 4.5; F <- 0.03; K <- 0.03; vol <- 0.18; tau <- 3.0
  g <- swaption_black_price_greeks(A,F,K,vol,tau)
  d_fd <- fd_central(function(x) swaption_black_price_greeks(A,x,K,vol,tau)$price, F, 1e-6)
  v_fd <- fd_central(function(v) swaption_black_price_greeks(A,F,K,v,tau)$price, vol, 1e-6)
  expect_lt(abs(d_fd - g$delta_F), 1e-6)
  expect_lt(abs(v_fd - g$vega), 1e-6)
})

test_that("Curve bump reduces discount factors", {
  ois <- data.frame(tenor=c("1Y","2Y","3Y","5Y"), rate=c(0.03,0.031,0.032,0.033))
  val <- as.Date("2025-01-02")
  disc <- ois_bootstrap(ois, val, fixed_leg_freq="1M", spot_lag=2L)
  bumped <- bump_ois_curve_zeros(disc, shape="parallel", magnitude_bp=10)
  expect_true(all(bumped$nodes$df <= disc$nodes$df + 1e-12))
})
