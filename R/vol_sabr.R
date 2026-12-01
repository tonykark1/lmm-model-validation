#' SABR (Hagan) implied Black vol and calibration helpers
#'
#' Provides:
#'  - sabr_black_vol(F, K, T, alpha, beta, rho, nu)
#'  - calibrate_sabr(strikes, vols, F, T, beta = 0.5)
#'
#' @param F forward
#' @param K strike
#' @param T expiry in years
#' @param alpha,beta,rho,nu SABR parameters
#' @export
sabr_black_vol <- function(F, K, T, alpha, beta, rho, nu) {
  # Handle ATM K=F using limiting formula
  if (abs(K - F) < 1e-12) {
    FKb <- F^(1 - beta)
    term1 <- (alpha / (FKb)) * (1 + (( (1 - beta)^2 * alpha^2 ) / (24 * F^(2 - 2*beta)) + (rho * beta * nu * alpha) / (4 * F^(1 - beta)) + ((2 - 3*rho^2) * nu^2 / 24)) * T)
    return(term1)
  }
  # Log-moneyness and z/chi(z)
  one_minus_beta <- 1 - beta
  FKb <- (F * K) ** (one_minus_beta / 2.0)
  logFK <- log(F / K)
  z <- (nu / alpha) * FKb * logFK
  x_z <- log( (sqrt(1 - 2*rho*z + z*z) + z - rho) / (1 - rho) )
  denom <- FKb * (1 + (one_minus_beta**2 / 24) * (logFK**2) + (one_minus_beta**4 / 1920) * (logFK**4))
  vol0 <- (alpha / denom) * (z / x_z)
  # time-dependent correction
  corr <- 1 + ( ((one_minus_beta**2) * alpha**2) / (24 * (F*K)**(one_minus_beta)) + (rho * beta * nu * alpha) / (4 * (F*K)**(one_minus_beta/2)) + ((2 - 3*rho**2) * nu**2 / 24) ) * T
  vol0 * corr
}

#' Calibrate SABR to a smile (single expiry)
#' @param strikes numeric vector of strikes
#' @param vols numeric vector of Black vols (same length as strikes)
#' @param F forward
#' @param T expiry in years
#' @param beta fixed beta in [0,1], default 0.5
#' @export
calibrate_sabr <- function(strikes, vols, F, T, beta = 0.5) {
  stopifnot(length(strikes) == length(vols), all(vols > 0), F > 0, T > 0)
  # objective: SSE
  obj <- function(par) {
    alpha <- abs(par[1]); rho <- max(min(par[2], 0.999), -0.999); nu <- abs(par[3])
    pred <- vapply(seq_along(strikes), function(i) sabr_black_vol(F, strikes[i], T, alpha, beta, rho, nu), numeric(1))
    sum((pred - vols)^2)
  }
  # initial guesses (heuristic): alpha ~ ATM vol * F^(1-beta), rho ~ 0, nu ~ 0.5*ATM vol
  K_atm <- F
  vol_atm <- vols[which.min(abs(strikes - F))]
  alpha0 <- vol_atm * (F ** (1 - beta))
  par0 <- c(alpha0, 0.0, max(vol_atm, 0.01))
  res <- optim(par0, obj, method="L-BFGS-B", lower=c(1e-6, -0.999, 1e-6), upper=c(5.0, 0.999, 5.0))
  list(alpha=abs(res$par[0+1]), beta=beta, rho=max(min(res$par[1+1], 0.999), -0.999), nu=abs(res$par[2+1]), value=res$value, convergence=res$convergence)
}
