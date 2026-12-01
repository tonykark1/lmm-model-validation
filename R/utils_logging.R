#' Simple timestamped logging utilities
#' @keywords internal
#' @param msg character message
#' @param ... additional values to paste after msg
#' @return invisible(NULL)
#' @examples
#' logger_info("Bootstrapping start")
#' @export
logger_info <- function(msg, ...) {
  stopifnot(is.character(msg), length(msg) == 1L)
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[INFO ] %s - %s", ts, sprintf(msg, ...)), "\n")
  invisible(NULL)
}

#' @rdname logger_info
#' @export
logger_warn <- function(msg, ...) {
  stopifnot(is.character(msg), length(msg) == 1L)
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[WARN ] %s - %s", ts, sprintf(msg, ...)), "\n")
  invisible(NULL)
}

#' @rdname logger_info
#' @export
logger_error <- function(msg, ...) {
  stopifnot(is.character(msg), length(msg) == 1L)
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[ERROR] %s - %s", ts, sprintf(msg, ...)), "\n")
  invisible(NULL)
}
