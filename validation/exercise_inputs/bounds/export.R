for(f in list.files("R",pattern="[.]R$",full.names=TRUE)) source(f)
ref <- readRDS("validation/results/cross_model.rds")
fx <- study_fixture()
ex <- c(5,9,13,17)
K <- ref$strike
for(beta in c(1,.1,.02)){
 rho <- build_correlation(fx$T_fix,beta)
 fit <- lmm_coterminal_rescale(fx,ex,20,4,fx$vol,rho,ref$targets$vol,fx$P0_fix1)
 sim <- lmm_simulate(fx$F0,fx$deltas,fx$T_fix,fx$T_pay,vol=fit$vol,rho=rho,steps_per_period=4,n_paths=24000,antithetic=TRUE,P0_fix1=fx$P0_fix1,seed=12345+round(beta*100))
 out <- file(paste0("validation/exercise_inputs/bounds/model",beta,".bin"),"wb")
 put <- function(x) writeBin(as.double(x),out)
 put(c(K,sim$N0,fx$F0,rho))
 for(s in 0:67) put(.lmm_vol_at(fit$vol,(s+.5)/16,20)*(fx$T_fix>s/16))
 for(e in ex){
  L <- sim$snapshots[[e]]
  z <- .berm_state(L,sim$numeraire[,e],sim$deltas,e,20,K,4)
  put(t(cbind(z$ex*sim$N0*1e4,z$S,L)))
 }
 bench <- price_bermudan_lsm(sim,ex,20,K,4)
 put(bench$price*1e4)
 close(out)
 print(c(beta,bench$price*1e4))
}
