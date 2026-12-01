#' rateslmm: multi-curve bootstrap, LIBOR market model and Hull-White pricing
#'
#' OIS and projection-curve bootstrapping, a LIBOR/forward market model Monte
#' Carlo engine (terminal and spot measures, predictor-corrector, PCA factors),
#' abcd volatility and caplet stripping, the Rebonato swaption approximation,
#' Hull-White one-factor pricing, Bermudan swaptions by Longstaff-Schwartz with
#' an Andersen-Broadie upper bound, and the validation studies behind the
#' package's validation report.
#'
#' @keywords internal
#' @importFrom stats optim pnorm dnorm rnorm uniroot qnorm median
#' @importFrom utils read.csv tail head
"_PACKAGE"
