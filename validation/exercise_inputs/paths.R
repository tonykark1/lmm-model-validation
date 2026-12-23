a <- commandArgs(TRUE)
for(f in list.files("R",pattern="[.]R$",full.names=TRUE)) source(f)
ref <- readRDS("validation/results/cross_model.rds")
fx <- study_fixture()
ex <- c(5,9,13,17)
K <- ref$strike + as.numeric(a[4])/10000
rho <- build_correlation(fx$T_fix,as.numeric(a[2]))
fit <- lmm_coterminal_rescale(fx,ex,20,4,fx$vol,rho,ref$targets$vol,fx$P0_fix1)
file <- file(a[1],"wb")
for(j in 1:2){
  sim <- lmm_simulate(fx$F0,fx$deltas,fx$T_fix,fx$T_pay,vol=fit$vol,rho=rho,
    steps_per_period=as.integer(a[3]),n_paths=as.integer(a[5])*j,
    antithetic=TRUE,P0_fix1=fx$P0_fix1,seed=as.numeric(a[6])+j)
  bench <- price_bermudan_lsm(sim,ex,20,K,4,if(j==1) NULL else bench$policy)
  for(e in ex){
    L <- sim$snapshots[[e]]
    z <- .berm_state(L,sim$numeraire[,e],sim$deltas,e,20,K,4)
    # Remaining annual forward blocks and their within-block slopes.
    blocks <- seq(e,20,4)
    state <- cbind(z$ex*sim$N0*1e4,(z$S-K)*100,L[,e:20]*100)
    writeBin(as.double(state),file)
  }
  writeBin(as.double(bench$price*1e4),file)
  rm(sim)
}
close(file)
