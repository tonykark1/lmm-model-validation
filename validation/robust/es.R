# Real-valued loss in bp. W1 uses absolute distance in the same units.
rolling_es <- function(loss, window = 500L, level = .975) {
  stopifnot(is.numeric(loss), all(is.finite(loss)), length(window) == 1L,
            window >= 2L, window < length(loss), window == floor(window),
            length(level) == 1L, level > 0, level < 1)
  day <- seq.int(window + 1L, length(loss))
  result <- t(vapply(day, function(i) {
    h <- loss[seq.int(i - window, i - 1L)]
    q <- unname(quantile(h, level, type = 1))
    # Positive-part formula includes fractional mass at the quantile.
    c(var = q, es = q + mean(pmax(h - q, 0)) / (1 - level))
  }, numeric(2)))
  data.frame(day, loss = loss[day], result, level)
}

stress_es <- function(forecasts, radius_bp) {
  stopifnot(length(radius_bp) == 1L, is.finite(radius_bp), radius_bp >= 0)
  f <- forecasts
  f$robust_es <- f$es + radius_bp / (1 - f$level)
  # This identification residual has zero expectation at the true VaR and ES.
  f$residual <- f$var + pmax(f$loss - f$var, 0) / (1 - f$level) - f$robust_es
  f
}
