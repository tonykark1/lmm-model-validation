#' Projection Curve Bootstrapper (Multi-Curve Framework)
#'
#' Builds an IBOR projection curve (e.g., 3M/6M) using:
#'  - Short-end deposits (single-period)
#'  - Par IRS quotes (fixed vs IBOR float), discounting on an input OIS curve
#'
#' The algorithm bootstraps forward rates bucket-by-bucket over the floating accrual
#' schedule. For a swap with quoted par rate S_k to maturity T_k:
#'   S_k * PV01_fixed(0,T_k)  =  sum_i alpha_i^float * D_d(0, t_{i+1}) * F_i
#' where D_d are OIS discount factors, alpha_i are float accrual fractions, and
#' F_i are the unknown forward rates for each float period. At each new maturity,
#' all earlier F_i are known, enabling a direct solve for the last F.
#'
#' @param discount_curve list as returned by ois_bootstrap()
#' @param valuation_date Date value date
#' @param float_freq character accrual frequency for the floating leg (e.g., "3M","6M")
#' @param float_dcc character day-count for floating leg (default "ACT/360")
#' @param deposits data.frame with columns tenor, rate (optional, can be empty)
#' @param swaps data.frame with columns tenor, rate for par swap quotes
#' @param fixed_leg_freq character fixed leg frequency (default "1Y")
#' @param fixed_leg_dcc character fixed leg day-count (default "30E/360")
#' @param spot_lag integer business days to spot (default 2)
#' @param holidays Date vector of holidays (for spot, following adjustment)
#' @return list with fields: forwards (data.frame), interpolate_forward (function), par_swap (function), meta (list)
#' @export
projection_curve_bootstrap <- function(discount_curve,
                                       valuation_date,
                                       float_freq = "3M",
                                       float_dcc = "ACT/360",
                                       deposits = data.frame(tenor=character(), rate=numeric()),
                                       swaps,
                                       fixed_leg_freq = "1Y",
                                       fixed_leg_dcc = "30E/360",
                                       spot_lag = 2L,
                                       holidays = as.Date(character())) {
  # validations
  if (!inherits(valuation_date, "Date")) stop("valuation_date must be Date")
  if (!is.list(discount_curve) || is.null(discount_curve$interpolate)) stop("discount_curve must be from ois_bootstrap()")

  if (!is.data.frame(swaps) || !all(c("tenor","rate") %in% names(swaps))) stop("swaps must have tenor, rate")
  if (!is.data.frame(deposits)) stop("deposits must be a data.frame (possibly empty)")

  # spot
  spot <- adjust_following(advance_business_days(valuation_date, spot_lag, holidays), holidays)

  # helper: schedule builder
  build_schedule <- function(start_date, end_date, freq) {
    dates <- c(start_date)
    cur <- start_date
    repeat {
      nxt <- add_tenor(cur, freq)
      if (nxt >= end_date) { dates <- c(dates, end_date); break }
      dates <- c(dates, nxt); cur <- nxt
    }
    dates
  }

  # parse maturities
  if (nrow(deposits) > 0) {
    deposits$maturity <- as.Date(vapply(deposits$tenor, function(x) add_tenor(spot, x), as.Date(spot)))
    deposits <- deposits[order(deposits$maturity), ]
  } else {
    deposits <- data.frame(tenor=character(), rate=numeric(), maturity=as.Date(character()))
  }
  swaps$maturity <- as.Date(vapply(swaps$tenor, function(x) add_tenor(spot, x), as.Date(spot)))
  swaps <- swaps[order(swaps$maturity), ]

  # forward buckets we will discover (start,end,alpha,forward,disc_end)
  forwards <- data.frame(
    start = as.Date(character()),
    end   = as.Date(character()),
    alpha = numeric(),
    F     = numeric(),
    D_end = numeric(),
    stringsAsFactors = FALSE
  )

  # incorporate deposit instruments first (single period from spot to T_dep)
  if (nrow(deposits) > 0) {
    for (i in seq_len(nrow(deposits))) {
      T_dep <- deposits$maturity[i]
      if (T_dep <= spot) next
      alpha <- day_count_fraction(spot, T_dep, float_dcc)
      Fdep  <- deposits$rate[i]
      D_end <- discount_curve$interpolate(T_dep) # OIS DF for discounting (used for reporting)
      forwards <- rbind(forwards, data.frame(start=spot, end=T_dep, alpha=alpha, F=Fdep, D_end=D_end))
    }
  }

  # function to compute PV01 for fixed leg for a given maturity
  pv01_fixed <- function(T_mat) {
    sched <- build_schedule(spot, T_mat, fixed_leg_freq)
    alphas <- vapply(1:(length(sched)-1), function(j) day_count_fraction(sched[j], sched[j+1], fixed_leg_dcc), numeric(1))
    pays   <- sched[-1]
    dfs    <- vapply(pays, function(d) discount_curve$interpolate(d), numeric(1))
    sum(alphas * dfs)
  }

  # function to ensure forward bucket exists up to a date; grow buckets in float_freq steps
  ensure_bucket_grid <- function(last_end, target_end) {
    # returns list of new bucket end dates (exclusive of last_end, inclusive of target_end)
    new_ends <- c()
    cur <- last_end
    repeat {
      nxt <- add_tenor(cur, float_freq)
      if (nxt >= target_end) { new_ends <- c(new_ends, target_end); break }
      new_ends <- c(new_ends, nxt); cur <- nxt
    }
    new_ends
  }

  # current end of known forwards
  cur_end <- if (nrow(forwards) > 0) max(forwards$end) else spot

  # iterate swaps by maturity; at each, solve for the last forward in its float schedule
  for (k in seq_len(nrow(swaps))) {
    T_k <- swaps$maturity[k]
    S_k <- swaps$rate[k]

    # grow grid up to T_k
    new_ends <- ensure_bucket_grid(cur_end, T_k)
    for (e in new_ends) {
      start <- if (nrow(forwards) > 0) max(forwards$end) else spot
      alpha <- day_count_fraction(start, e, float_dcc)
      D_end <- discount_curve$interpolate(e)
      # placeholder F; to be solved at the maturity step (for last bucket). For intermediate
      # buckets before the final maturity, we'll temporarily assign NA and solve when the first
      # swap that includes this bucket appears.
      forwards <- rbind(forwards, data.frame(start=start, end=e, alpha=alpha, F=NA_real_, D_end=D_end))
    }
    cur_end <- max(forwards$end)

    # identify float schedule indices included in this swap
    idx <- which(forwards$end <= T_k)
    # compute RHS known sum with currently known F (ignore the last NA; we'll solve it)
    # PV float = sum alpha_i * D_end_i * F_i
    # unknown is last index in idx
    last_i <- max(idx)
    known_idx <- idx[idx != last_i]
    known_sum <- 0.0
    if (length(known_idx) > 0) {
      if (any(is.na(forwards$F[known_idx]))) {
        # if earlier F are still NA (e.g., first swap defines multiple buckets), set them to the swap rate as an initial assumption and then overwrite progressively.
        # However, we need a deterministic bootstrapping; we solve backwards from earliest swap. Here, fill earlier NA with the swap rate proxy.
        forwards$F[known_idx][is.na(forwards$F[known_idx])] <- S_k
      }
      known_sum <- sum(forwards$alpha[known_idx] * forwards$D_end[known_idx] * forwards$F[known_idx])
    }

    denom <- forwards$alpha[last_i] * forwards$D_end[last_i]
    if (denom <= 0) stop("Invalid denominator in forward solve (check discount curve)")

    # target fixed leg PV
    PV01 <- pv01_fixed(T_k)
    F_last <- (S_k * PV01 - known_sum) / denom
    forwards$F[last_i] <- F_last
  }

  # simple sanity: fill any remaining NA (shouldn't happen) by carrying last known F
  if (any(is.na(forwards$F))) {
    na_idx <- which(is.na(forwards$F))
    for (ii in na_idx) {
      prev <- max(0, ii-1)
      forwards$F[ii] <- if (prev >= 1) forwards$F[prev] else swaps$rate[1]
    }
  }

  # par swap calculator for arbitrary maturity (aligned to float grid)
  par_swap_fn <- function(T_mat) {
    # compute PV01 fixed
    PV01 <- pv01_fixed(T_mat)
    # sum float legs up to T_mat
    idx <- which(forwards$end <= T_mat)
    if (length(idx) == 0) return(NA_real_)
    float_PV <- sum(forwards$alpha[idx] * forwards$D_end[idx] * forwards$F[idx])
    S <- float_PV / PV01
    as.numeric(S)
  }

  # forward interpolation: piecewise-constant by bucket
  interp_fwd <- function(d1, d2) {
    # return forward for the bucket [d1,d2]; if exact bucket not present, approximate by nearest bucket containing d2
    idx <- which(forwards$start <= d1 & forwards$end >= d2)
    if (length(idx) == 0) {
      # find closest with same end
      idx <- which.min(abs(as.numeric(forwards$end - d2)))
    }
    forwards$F[idx[1]]
  }

  list(
    forwards = forwards,
    interpolate_forward = interp_fwd,
    par_swap = par_swap_fn,
    meta = list(
      valuation_date = valuation_date,
      spot_date = spot,
      float_freq = float_freq,
      float_dcc = float_dcc,
      fixed_leg_freq = fixed_leg_freq,
      fixed_leg_dcc = fixed_leg_dcc
    )
  )
}
