#' Projection curve bootstrap (multi-curve)
#'
#' Builds an IBOR-style projection curve (e.g. 3M or 6M) from short-end
#' deposits and par swaps, discounting on an OIS curve. Float accrual
#' buckets follow the float schedule from spot. For a par swap S_k to T_k:
#'   S_k * PV01_fixed(T_k) = sum_i alpha_i * D(t_(i+1)) * F_i
#' with D the OIS discount factors. Buckets already known from shorter
#' instruments are fixed; the new buckets up to T_k share one flat forward,
#' which is solved in closed form. So every input reprices exactly, and the
#' forward curve is piecewise flat between pillars (no sawtooth).
#'
#' Deposits: the first deposit sets the forward from spot to its maturity.
#' Later deposits set the forward between consecutive deposit maturities,
#' using simple-compounded pseudo discount factors on the projection curve.
#'
#' @param discount_curve object from ois_bootstrap()
#' @param valuation_date Date
#' @param float_freq float-leg frequency ("3M", "6M")
#' @param float_dcc float-leg day count (default "ACT/360")
#' @param deposits data.frame(tenor, rate), may be empty
#' @param swaps data.frame(tenor, rate) of par swap quotes
#' @param fixed_leg_freq fixed-leg frequency (default "1Y")
#' @param fixed_leg_dcc fixed-leg day count (default "30E/360")
#' @param spot_lag business days to spot
#' @param holidays Date vector of holidays
#' @return list: forwards (start, end, alpha, F, D_end), interpolate_forward(),
#'   par_swap(), meta
#' @export
projection_curve_bootstrap <- function(discount_curve,
                                       valuation_date,
                                       float_freq = "3M",
                                       float_dcc = "ACT/360",
                                       deposits = data.frame(tenor = character(), rate = numeric()),
                                       swaps,
                                       fixed_leg_freq = "1Y",
                                       fixed_leg_dcc = "30E/360",
                                       spot_lag = 2L,
                                       holidays = as.Date(character())) {
  if (!inherits(valuation_date, "Date")) stop("valuation_date must be Date")
  if (!is.list(discount_curve) || is.null(discount_curve$interpolate)) stop("discount_curve must be from ois_bootstrap()")
  if (!is.data.frame(swaps) || !all(c("tenor", "rate") %in% names(swaps))) stop("swaps must have tenor, rate")
  if (!is.data.frame(deposits)) stop("deposits must be a data.frame (possibly empty)")

  spot <- adjust_following(advance_business_days(valuation_date, spot_lag, holidays), holidays)
  to_dates <- function(tenors) do.call(c, lapply(tenors, function(x) add_tenor(spot, x)))

  forwards <- data.frame(start = as.Date(character()), end = as.Date(character()),
                         alpha = numeric(), F = numeric(), D_end = numeric())
  add_bucket <- function(fw, s, e, F) {
    rbind(fw, data.frame(start = s, end = e, alpha = day_count_fraction(s, e, float_dcc),
                         F = F, D_end = discount_curve$interpolate(e)))
  }

  # --- deposits ---
  cur_end <- spot
  if (nrow(deposits) > 0) {
    deposits$rate <- as.numeric(deposits$rate)
    deposits$maturity <- to_dates(deposits$tenor)
    deposits <- deposits[order(deposits$maturity), ]
    pseudo_df_prev <- 1.0
    for (i in seq_len(nrow(deposits))) {
      T_dep <- deposits$maturity[i]
      if (T_dep <= cur_end) next
      pseudo_df <- 1 / (1 + deposits$rate[i] * day_count_fraction(spot, T_dep, float_dcc))
      a <- day_count_fraction(cur_end, T_dep, float_dcc)
      forwards <- add_bucket(forwards, cur_end, T_dep, (pseudo_df_prev / pseudo_df - 1) / a)
      pseudo_df_prev <- pseudo_df
      cur_end <- T_dep
    }
  }

  pv01_fixed <- function(T_mat) {
    sched <- make_schedule(spot, T_mat, fixed_leg_freq)
    alphas <- vapply(seq_len(length(sched) - 1L), function(j) day_count_fraction(sched[j], sched[j + 1L], fixed_leg_dcc), numeric(1))
    sum(alphas * discount_curve$interpolate(sched[-1]))
  }

  # --- swaps ---
  swaps$rate <- as.numeric(swaps$rate)
  swaps$maturity <- to_dates(swaps$tenor)
  swaps <- swaps[order(swaps$maturity), ]
  for (k in seq_len(nrow(swaps))) {
    T_k <- swaps$maturity[k]
    S_k <- swaps$rate[k]
    if (T_k <= cur_end) stop(sprintf("swap %s matures inside the already bootstrapped region", swaps$tenor[k]))

    float_dates <- make_schedule(spot, T_k, float_freq)
    new_ends <- float_dates[float_dates > cur_end]
    n_before <- nrow(forwards)
    s <- cur_end
    for (j in seq_along(new_ends)) {
      forwards <- add_bucket(forwards, s, new_ends[j], NA_real_)
      s <- new_ends[j]
    }
    new_idx <- (n_before + 1L):nrow(forwards)
    old_idx <- seq_len(n_before)
    known <- sum(forwards$alpha[old_idx] * forwards$D_end[old_idx] * forwards$F[old_idx])
    weight <- sum(forwards$alpha[new_idx] * forwards$D_end[new_idx])
    if (weight <= 0) stop("Invalid annuity in forward solve (check discount curve)")
    forwards$F[new_idx] <- (S_k * pv01_fixed(T_k) - known) / weight
    cur_end <- T_k
  }

  par_swap_fn <- function(T_mat) {
    T_mat <- as.Date(T_mat)
    idx <- which(forwards$end <= T_mat)
    if (length(idx) == 0 || max(forwards$end[idx]) != T_mat) return(NA_real_)
    sum(forwards$alpha[idx] * forwards$D_end[idx] * forwards$F[idx]) / pv01_fixed(T_mat)
  }

  # forward for the bucket containing [d1, d2]; nearest bucket end otherwise
  interp_fwd <- function(d1, d2) {
    idx <- which(forwards$start <= d1 & forwards$end >= d2)
    if (length(idx) == 0) idx <- which.min(abs(as.numeric(forwards$end - d2)))
    forwards$F[idx[1]]
  }

  list(
    forwards = forwards,
    interpolate_forward = interp_fwd,
    par_swap = par_swap_fn,
    meta = list(valuation_date = valuation_date, spot_date = spot,
                float_freq = float_freq, float_dcc = float_dcc,
                fixed_leg_freq = fixed_leg_freq, fixed_leg_dcc = fixed_leg_dcc)
  )
}
