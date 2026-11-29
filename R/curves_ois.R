#' OIS Discount Curve Bootstrapper
#'
#' Bootstraps discount factors from OIS par rates using the relation:
#'   R_k * sum_i alpha_i * P(0,t_i) = 1 - P(0,T_k)
#' for a fixed-leg accrual schedule with frequency `fixed_leg_freq`.
#'
#' @param quotes data.frame with columns: tenor (e.g., "1M","3M","1Y"), rate (decimal)
#' @param valuation_date Date value date
#' @param fixed_leg_freq character frequency for fixed leg (e.g., "1M","3M","6M","1Y")
#' @param fixed_leg_dcc day count convention for fixed leg (default "ACT/360")
#' @param spot_lag integer business days to spot (default 2)
#' @param holidays Date vector of holidays for business day adjust/spot calc
#' @param dc_for_time day count for internal time metric (default "ACT/365F")
#' @param check_noarb logical enforce monotone DF (allow tiny epsilon)
#' @return list with fields: nodes (data.frame date, tenor, df, tau, zero), interpolate(df function), meta (list)
#' @export
ois_bootstrap <- function(quotes,
                          valuation_date,
                          fixed_leg_freq = "1M",
                          fixed_leg_dcc = "ACT/360",
                          spot_lag = 2L,
                          holidays = as.Date(character()),
                          dc_for_time = "ACT/365F",
                          check_noarb = TRUE) {
  # --- validations ---
  if (!inherits(valuation_date, "Date")) stop("valuation_date must be Date")
  if (!is.data.frame(quotes) || !all(c("tenor","rate") %in% names(quotes))) stop("quotes must have tenor, rate")
  if (nrow(quotes) < 2) stop("provide at least two maturities")

  # spot date
  spot <- adjust_following(advance_business_days(valuation_date, spot_lag, holidays), holidays)

  # maturity dates from tenors
  quotes$maturity <- as.Date(vapply(quotes$tenor, function(x) add_tenor(spot, x), as.Date(spot)))
  # sort by maturity
  quotes <- quotes[order(quotes$maturity), ]
  # ensure unique maturities
  if (any(duplicated(quotes$maturity))) stop("duplicate maturities after tenor parsing")

  # storage for nodes
  node_dates <- c(spot)
  node_dfs <- c(1.0)

  # helper to compute alpha schedule between prev and current dates
  accrual_schedule <- function(start_date, end_date, freq) {
    # build schedule advancing by freq (e.g., "1M") until end_date
    dates <- c(start_date)
    cur <- start_date
    while (TRUE) {
      nxt <- add_tenor(cur, freq)
      if (nxt >= end_date) { dates <- c(dates, end_date); break }
      dates <- c(dates, nxt)
      cur <- nxt
    }
    # convert to accrual periods [d[i], d[i+1]]
    return(dates)
  }

  # iterate maturities
  for (k in seq_len(nrow(quotes))) {
    T_k <- quotes$maturity[k]
    R_k <- quotes$rate[k]
    # build fixed leg schedule from spot to T_k
    sched <- accrual_schedule(spot, T_k, fixed_leg_freq)
    # alphas and known DFs at schedule dates (excluding start)
    alphas <- numeric(length(sched) - 1L)
    disc   <- numeric(length(sched) - 1L)
    for (i in 1:(length(sched) - 1L)) {
      alphas[i] <- day_count_fraction(sched[i], sched[i+1], fixed_leg_dcc)
      # get DF at payment date (may need interpolation if not bootstrapped yet)
      d_i <- sched[i+1]
      if (d_i %in% node_dates) {
        disc[i] <- node_dfs[match(d_i, node_dates)]
      } else {
        # interpolate on ln DF using known nodes
        disc[i] <- interp_log_linear_df(node_dates, node_dfs, d_i, dc_convention = dc_for_time)
      }
    }
    # compute P(0,T_k) using bootstrap identity
    sum_known <- sum(alphas[-length(alphas)] * disc[-length(disc)], na.rm = TRUE)
    alpha_k   <- alphas[length(alphas)]
    # If last payment DF is unknown (it is, for the new node), exclude it from sum
    P_Tk <- (1 - R_k * sum_known) / (1 + R_k * alpha_k)
    if (!is.finite(P_Tk) || P_Tk <= 0) stop(sprintf("Non-positive DF at maturity %s", as.character(T_k)))
    # append node
    node_dates <- c(node_dates, T_k)
    node_dfs   <- c(node_dfs, P_Tk)

    # no-arbitrage (weak): ensure non-increasing DF within epsilon
    if (check_noarb) {
      eps <- 1e-10
      if (length(node_dfs) >= 2) {
        if (node_dfs[length(node_dfs)] - node_dfs[length(node_dfs)-1] > eps) {
          stop("No-arbitrage violation: discount factors increased")
        }
      }
    }
  }

  # compute taus and zero rates (cont comp)
  tau <- sapply(node_dates, function(d) day_count_fraction(spot, d, dc_for_time))
  zero <- -log(node_dfs) / pmax(tau, 1e-12)  # avoid div by zero at spot

  nodes <- data.frame(
    date = node_dates,
    tenor = c("0D", as.character(quotes$tenor)),
    df = node_dfs,
    tau = tau,
    zero = zero
  )

  # return interpolation closure
  interp_fun <- function(q_dates) {
    interp_log_linear_df(nodes$date, nodes$df, q_dates, dc_convention = dc_for_time)
  }

  list(
    nodes = nodes,
    interpolate = interp_fun,
    meta = list(spot_date = spot,
                valuation_date = valuation_date,
                fixed_leg_freq = fixed_leg_freq,
                fixed_leg_dcc = fixed_leg_dcc,
                dc_for_time = dc_for_time)
  )
}
