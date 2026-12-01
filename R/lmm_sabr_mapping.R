#' Map SABR ATM caplet vols into LMM instantaneous vols (simple constant mapping)
#'
#' For each forward bucket i (reset at T_i), we set a constant instantaneous vol sigma_i
#' such that Black ATM caplet vol ≈ sigma_i, assuming flat in time to T_i.
#' This is a first-order mapping adequate for building an initial LMM volatility vector.
#' @keywords internal
#' @noRd
map_sabr_atm_to_lmm <- function(atm_caplet_vols) {
  # identity mapping (assumes vol is instantaneous constant to expiry)
  as.numeric(atm_caplet_vols)
}
