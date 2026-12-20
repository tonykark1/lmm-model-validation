for (file in list.files("R",pattern="[.]R$",full.names=TRUE)) source(file)
source("validation/adjoint/adjoint.R")
fx <- study_fixture(6L)
for (i in c(1L,4L,6L)) {
  K <- fx$F0[i]
  r <- caplet_adjoint(fx,i,K)
  price <- function(F) {
    sim <- lmm_simulate(F,fx$deltas,fx$T_fix,fx$T_pay,vol=fx$vol,beta=fx$beta,
                        scheme="euler",measure="terminal",n_paths=4000L,
                        steps_per_period=2L,seed=17L,P0_fix1=fx$P0_fix1)
    price_caplet_mc(sim,i,K)$price
  }
  fd <- vapply(seq_along(fx$F0),function(j) {
    bump <- numeric(length(fx$F0))
    bump[j] <- h <- 1e-8
    (price(fx$F0+bump)-price(fx$F0-bump))/(2*h)
  },numeric(1))
  cat("Caplet",i,"max absolute delta error",max(abs(fd-r$delta)),"\n")
  stopifnot(abs(price(fx$F0)-r$price)<1e-13, max(abs(fd-r$delta))<1e-7)
}
