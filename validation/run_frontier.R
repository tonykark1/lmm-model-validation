# All studies use base R. Fetch the external test fixture once if missing.
run <- function(script,...) {
  file <- file.path("validation",paste0(script,".R"))
  status <- system2(file.path(R.home("bin"),"Rscript"),c(file,...))
  if (status!=0) stop(file," failed")
}
run("frontier")
run("g2/run")
run("accrued")
run("adjoint/run")
run("robust/check")
run("robust/study","validation/robust/results.csv")
run("smile/check")
quotes <- "validation/free_data/normal.csv"
if (!file.exists(quotes)) run("free_data/fetch")
run("smile/study",quotes,"validation/smile/results.csv")
if ("--dtcc" %in% commandArgs(TRUE)) run("free_data/dtcc","2026-12-17")
