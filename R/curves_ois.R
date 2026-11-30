#' OIS discount curve bootstrap
#'
#' Bootstraps discount factors from OIS par rates. For each quote with
#' maturity T_k and fixed-leg schedule t_1..t_n = T_k, the par condition is
#'   R_k * sum_i alpha_i * P(0, t_i) = 1 - P(0, T_k).
#' Coupon dates that fall between the previous pillar and T_k are valued with
#' the same log-linear interpolation the finished curve uses, and P(0, T_k) is
#' solved with a 1-D root search. So every input quote reprices exactly on the
#' final curve (not only on an intermediate one).
#'
#' Conventions and simplifications: the curve is anchored at the spot date
#' (P(spot) = 1); schedules are unadjusted; the time axis is `dc_for_time`.
#'
#' @param quotes data.frame with columns tenor (e.g. "1M", "1Y") and rate (decimal)
#' @param valuation_date Date
#' @param fixed_leg_freq fixed-leg payment frequency (e.g. "1M", "1Y")
#' @param fixed_leg_dcc fixed-leg day count (default "ACT/360")
#' @param spot_lag business days from valuation date to spot
#' @param holidays Date vector of holidays
#' @param dc_for_time day count for the interpolation time axis
#' @param check_noarb stop if discount factors increase with maturity
#' @return object of class "discount_curve": nodes, interpolate(), par_rate(), meta
#' @export
ois_bootstrap <- function(quotes,
                          valuation_date,
                          fixed_leg_freq = "1M",
                          fixed_leg_dcc = "ACT/360",
                          spot_lag = 2L,
                          holidays = as.Date(character()),
                          dc_for_time = "ACT/365F",
                          check_noarb = TRUE) {
  if (!inherits(valuation_date, "Date")) stop("valuation_date must be Date")
  if (!is.data.frame(quotes) || !all(c("tenor", "rate") %in% names(quotes))) stop("quotes must have tenor, rate")
  if (nrow(quotes) < 2) stop("provide at least two maturities")
  quotes$rate <- as.numeric(quotes$rate)

  spot <- adjust_following(advance_business_days(valuation_date, spot_lag, holidays), holidays)
  quotes$maturity <- do.call(c, lapply(quotes$tenor, function(x) add_tenor(spot, x)))
  quotes <- quotes[order(quotes$maturity), ]
  if (any(duplicated(quotes$maturity))) stop("duplicate maturities after tenor parsing")

  node_dates <- spot
  node_dfs <- 1.0

  for (k in seq_len(nrow(quotes))) {
    T_k <- quotes$maturity[k]
    R_k <- quotes$rate[k]
    sched <- make_schedule(spot, T_k, fixed_leg_freq)
    pays <- sched[-1]
    alphas <- vapply(seq_along(pays), function(i) day_count_fraction(sched[i], sched[i + 1L], fixed_leg_dcc), numeric(1))

    par_gap <- function(P) {
      dfs <- interp_log_linear_df(c(node_dates, T_k), c(node_dfs, P), pays, dc_for_time)
      R_k * sum(alphas * dfs) - (1 - P)
    }
    # par_gap is increasing in P; bracket generously
    sol <- stats::uniroot(par_gap, lower = 1e-8, upper = 2, tol = 1e-15, maxiter = 200)
    P_Tk <- sol$root
    if (!is.finite(P_Tk) || P_Tk <= 0) stop(sprintf("Non-positive DF at maturity %s", as.character(T_k)))

    if (check_noarb && P_Tk - node_dfs[length(node_dfs)] > 1e-12) {
      stop(sprintf("No-arbitrage violation: DF increases at %s", as.character(T_k)))
    }
    node_dates <- c(node_dates, T_k)
    node_dfs <- c(node_dfs, P_Tk)
  }

  tau <- vapply(node_dates, function(d) day_count_fraction(spot, d, dc_for_time), numeric(1))
  zero <- -log(node_dfs) / pmax(tau, 1e-12)
  zero[tau <= 0] <- zero[which(tau > 0)[1]]  # spot node: use the short-end limit, not 0/0
  nodes <- data.frame(date = node_dates,
                      tenor = c("0D", as.character(quotes$tenor)),
                      df = node_dfs, tau = tau, zero = zero,
                      stringsAsFactors = FALSE)

  interp_fun <- function(q_dates) {
    interp_log_linear_df(nodes$date, nodes$df, as.Date(q_dates), dc_convention = dc_for_time)
  }

  # model par OIS rate for a tenor (or maturity date) on the fitted curve
  par_rate <- function(tenor_or_date) {
    T_mat <- if (inherits(tenor_or_date, "Date")) tenor_or_date else add_tenor(spot, tenor_or_date)
    sched <- make_schedule(spot, T_mat, fixed_leg_freq)
    alphas <- vapply(seq_len(length(sched) - 1L), function(i) day_count_fraction(sched[i], sched[i + 1L], fixed_leg_dcc), numeric(1))
    (1 - interp_fun(T_mat)) / sum(alphas * interp_fun(sched[-1]))
  }

  structure(list(
    nodes = nodes,
    interpolate = interp_fun,
    par_rate = par_rate,
    meta = list(spot_date = spot,
                valuation_date = valuation_date,
                fixed_leg_freq = fixed_leg_freq,
                fixed_leg_dcc = fixed_leg_dcc,
                dc_for_time = dc_for_time)
  ), class = c("discount_curve", "list"))
}
