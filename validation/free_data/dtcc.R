# From package root: Rscript validation/free_data/dtcc.R 2026-12-17 [local ZIP]
args <- commandArgs(trailingOnly = TRUE)
day <- if (length(args)) args[1] else "2026-12-17"
stopifnot(identical(as.character(as.Date(day)), day))
stem <- paste0("CFTC_CUMULATIVE_RATES_", gsub("-", "_", day))
src <- if (length(args) >= 2) args[2] else tempfile(fileext = ".zip")
if (length(args) < 2) {
  download.file(paste0("https://pddata.dtcc.com/ppd/api/report/cumulative/cftc/",
                       stem, ".zip"), src, mode = "wb")
}
x <- read.csv(unz(src, paste0(stem, ".csv")), colClasses = "character")
stopifnot(!anyDuplicated(x$Dissemination.Identifier))
# Keep only new, standalone standardized EUR European call or put reports.
y <- subset(x, Action.type == "NEWT" & Event.type == "TRAD" &
              startsWith(Execution.Timestamp, day) &
              Package.indicator == "FALSE" & Non.standardized.term.indicator == "FALSE" &
              UPI.FISN %in% c("NA/O Call Epn Fxd Flt EUR", "NA/O P Epn Fxd Flt EUR") &
              UPI.Underlier.Name == "NA/Swap Fxd Flt EUR" &
              Notional.currency.Leg.1 == "EUR" & Option.Premium.Currency == "EUR" &
              Strike.price.notation == "3" & First.exercise.date == Expiration.Date &
              !(Dissemination.Identifier %in% x$Original.Dissemination.Identifier))
# A trailing '+' signals capped disclosure and fails numeric conversion.
amount <- function(v) suppressWarnings(as.numeric(gsub(",", "", v, fixed = TRUE)))
out <- data.frame(id = y$Dissemination.Identifier, timestamp = y$Execution.Timestamp,
                  fisn = y$UPI.FISN, upi = y$Unique.Product.Identifier,
                  expiry_date = as.Date(y$Expiration.Date),
                  maturity_date = as.Date(y$Maturity.date.of.the.underlier),
                  strike = amount(y$Strike.Price), premium = amount(y$Option.Premium.Amount),
                  notional = amount(y$Notional.amount.Leg.1))
out <- subset(out, expiry_date > as.Date(day) & maturity_date > expiry_date &
              is.finite(strike) & is.finite(premium) & is.finite(notional) &
              premium > 0 & notional > 0 & premium < notional)
stopifnot(nrow(out) > 0, !anyNA(out))
out$premium_bp <- 1e4 * out$premium / out$notional
write.csv(out, paste0("validation/free_data/dtcc_", day, ".csv"), row.names = FALSE)
cat(nrow(x), "reports,", nrow(y), "candidates,", nrow(out), "retained\n")
print(table(out$fisn))
