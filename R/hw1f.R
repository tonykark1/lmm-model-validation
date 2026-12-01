#' Hull-White 1F utilities: bond option, swaption (Jamshidian), calibration
#'
#' We work under the T0-forward measure for option expiry T0.
#' For ZCB option with underlying P(T0, Ti), define forward bond price F = P(0,Ti)/P(0,T0)
#' and lognormal vol sigma_b = B(T0,Ti)*sqrt(Var^(T0)(x)), where
#'   B(T0,Ti) = (1 - exp(-a*(Ti - T0))) / a
#'   Var^(T0)(x) = sigma^2/(2a) * (1 - exp(-2a*T0))
#' Then Black formula applies: price(0) = P(0,T0) * Black(F, K, sigma_b).
#'
#' Payer swaption is a put on a K-coupon bond with unit notional (strike 1):
#'   payoff = max( 1 - sum_i c_i P(T0,Ti), 0 ), where c_i = K*delta_i for i<N, c_N = K*delta_N + 1.
#' By Jamshidian, this equals sum_i c_i * Put_ZCB with strike K_i = P(T0,Ti; x*),
#' where x* solves sum_i c_i P(T0,Ti; x*) = 1 and P(T0,Ti; x) = F_i * exp( -B_i x - 0.5*B_i^2*v ).
#'
#' Compute year fraction
#' @keywords internal
#' @noRd
yf <- function(d0, d1, dcc="ACT/365F") day_count_fraction(d0,d1,dcc)

#' B(T0,Ti) function
#' @keywords internal
#' @noRd
B_hw <- function(a, T0, Ti) {
  if (Ti < T0) stop("Ti < T0")
  (1 - exp(-a*(as.numeric(Ti - T0)/365))) / a
}

#' Variance of x under T0-forward measure
#' @keywords internal
#' @noRd
var_x_T0 <- function(a, sigma, T0, valuation_date) {
  tau <- yf(valuation_date, T0, "ACT/365F")
  sigma*sigma/(2*a) * (1 - exp(-2*a*tau))
}

#' ZCB option price at time 0 under HW1F via Black mapping
#' @param P0T0,P0Ti discount factors to the option expiry and the bond maturity
#' @param K_bond strike (bond price)
#' @param a mean reversion
#' @param sigma short-rate volatility
#' @param valuation_date Date
#' @param T0,Ti option expiry and bond maturity Dates
#' @param call TRUE for a call, FALSE for a put
#' @export
hw1f_zcb_option <- function(P0T0, P0Ti, K_bond, a, sigma, valuation_date, T0, Ti, call=FALSE) {
  v <- var_x_T0(a, sigma, T0, valuation_date)
  B <- B_hw(a, T0, Ti)
  F <- P0Ti / P0T0
  vol_b <- B * sqrt(v)
  # Black on forward bond price, then discount by P0T0
  P0T0 * black_price(F, K_bond, vol_b, T=1.0, call=call)  # T in Black is 1 since vol_b already embeds T0 via v
}

#' Build fixed leg schedule dates from expiry
#' @keywords internal
#' @noRd
build_fixed_schedule <- function(expiry, tenor_end, fixed_leg_freq) {
  make_schedule(expiry, tenor_end, fixed_leg_freq)
}

#' Build annuity and forward swap rate from OIS discount curve
#' Swap starts at expiry T0 and ends at tenor_end, fixed freq given.
#' @param discount_curve object from ois_bootstrap()
#' @param valuation_date Date
#' @param expiry swap start (option expiry) Date
#' @param tenor_end swap end Date
#' @param fixed_leg_dcc fixed-leg day count
#' @param fixed_leg_freq fixed-leg frequency
#' @export
swap_annuity_and_forward <- function(discount_curve, valuation_date, expiry, tenor_end, fixed_leg_dcc="30E/360", fixed_leg_freq="1Y") {
  sched <- build_fixed_schedule(expiry, tenor_end, fixed_leg_freq)
  alphas <- vapply(1:(length(sched)-1), function(j) day_count_fraction(sched[j], sched[j+1], fixed_leg_dcc), numeric(1))
  pays <- sched[-1]
  dfs <- vapply(pays, function(d) discount_curve$interpolate(d), numeric(1))
  A <- sum(alphas * dfs)
  P0T0 <- discount_curve$interpolate(expiry)
  P0TN <- discount_curve$interpolate(tenor_end)
  F <- (P0T0 - P0TN) / A
  list(A=A, F=F, schedule=sched, alphas=alphas, pay_dates=pays, P0T0=P0T0, P0TN=P0TN)
}

#' Jamshidian payer swaption price under HW1F
#' @param discount_curve object from ois_bootstrap()
#' @param valuation_date Date
#' @param expiry option expiry Date
#' @param tenor_end swap end Date
#' @param K strike
#' @param a mean reversion
#' @param sigma short-rate volatility
#' @param fixed_leg_dcc fixed-leg day count
#' @param fixed_leg_freq fixed-leg frequency
#' @export
hw1f_payer_swaption_price <- function(discount_curve, valuation_date, expiry, tenor_end, K,
                                      a, sigma, fixed_leg_dcc="30E/360", fixed_leg_freq="1Y") {
  # Build schedule and constants
  sch <- swap_annuity_and_forward(discount_curve, valuation_date, expiry, tenor_end, fixed_leg_dcc, fixed_leg_freq)
  A <- sch$A; pays <- sch$pay_dates; alphas <- sch$alphas; P0T0 <- sch$P0T0
  N <- length(pays)
  # coupon coefficients c_i
  c <- K * alphas
  c[N] <- c[N] + 1.0

  # Precompute forward bond prices F_i and B_i and v
  v <- var_x_T0(a, sigma, expiry, valuation_date)
  B <- vapply(pays, function(Ti) B_hw(a, expiry, Ti), numeric(1))
  FwdBond <- vapply(pays, function(Ti) discount_curve$interpolate(Ti) / discount_curve$interpolate(expiry), numeric(1))

  # 
  # Solve for x* such that sum_i c_i * P(T0,Ti; x*) = 1, with P(T0,Ti;x) = F_i * exp(-B_i x - 0.5*B_i^2*v)
  f <- function(x) sum(c * FwdBond * exp(-B * x - 0.5 * B * B * v)) - 1.0

  # bracket root; function decreases in x
  x_low <- -10.0; x_high <- 10.0
  while (f(x_low) < 0) x_low <- x_low - 10.0
  while (f(x_high) > 0) x_high <- x_high + 10.0

  # bisection
  x_star <- 0.0
  for (iter in 1:100) {
    mid <- 0.5 * (x_low + x_high)
    val <- f(mid)
    if (abs(val) < 1e-12) { x_star <- mid; break }
    if (val > 0) x_low <- mid else x_high <- mid
    x_star <- mid
  }

  # strikes for each ZCB option
  K_i <- FwdBond * exp(-B * x_star - 0.5 * B * B * v)

  # Sum of puts on ZCBs
  price <- 0.0
  for (i in seq_len(N)) {
    price <- price + c[i] * hw1f_zcb_option(P0T0 = discount_curve$interpolate(expiry),
                                            P0Ti = discount_curve$interpolate(pays[i]),
                                            K_bond = K_i[i],
                                            a=a, sigma=sigma, valuation_date=valuation_date,
                                            T0=expiry, Ti=pays[i], call=FALSE)
  }
  price
}

#' Calibrate HW1F (a, sigma) to ATM vol matrix
#' quotes: data.frame with columns expiry, tenor, vol (Black ATM)
#' @param discount_curve object from ois_bootstrap()
#' @param valuation_date Date
#' @param quotes data.frame(expiry, tenor, vol) of ATM Black vols
#' @param fixed_leg_dcc fixed-leg day count
#' @param fixed_leg_freq fixed-leg frequency
#' @param a_init,sigma_init starting values
#' @export
calibrate_hw1f_atm <- function(discount_curve, valuation_date, quotes,
                               fixed_leg_dcc="30E/360", fixed_leg_freq="1Y",
                               a_init=0.03, sigma_init=0.01) {
  # precompute target set
  rows <- split(quotes, seq_len(nrow(quotes)))
  # objective: sum squared vol errors
  obj <- function(par) {
    a <- abs(par[1]); sigma <- abs(par[2])
    err2 <- 0.0
    for (r in rows) {
      T0 <- add_tenor(valuation_date, r$expiry)
      Tend <- add_tenor(T0, r$tenor)
      sch <- swap_annuity_and_forward(discount_curve, valuation_date, T0, Tend, fixed_leg_dcc, fixed_leg_freq)
      A <- sch$A; F <- sch$F; tau <- day_count_fraction(valuation_date, T0, "ACT/365F")
      K <- F # ATM
      price_model <- hw1f_payer_swaption_price(discount_curve, valuation_date, T0, Tend, K, a, sigma, fixed_leg_dcc, fixed_leg_freq)
      vol_imp <- implied_vol_black(price_model, A, F, K, tau)
      err <- if (is.na(vol_imp)) 1 else vol_imp - r$vol  # penalise prices outside Black range
      err2 <- err2 + err*err
    }
    err2
  }
  res <- optim(c(a_init, sigma_init), obj, method="L-BFGS-B", lower=c(1e-4, 1e-4), upper=c(1.0, 2.0))
  list(a=abs(res$par[1]), sigma=abs(res$par[2]), value=res$value, convergence=res$convergence)
}
