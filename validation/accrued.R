# Caplet already in accrual. Run from repository root.
for (f in list.files("R",pattern="\\.R$",full.names=TRUE)) source(f)
accrued_cap <- function(fix,start,asof,end,Frem,K,vol,shift=.02,regime=c(0,0)) {
  stopifnot(start<asof,asof<=end,asof<=max(fix$date)+1)
  past <- as.numeric(asof-start)/360
  left <- as.numeric(end-asof)/360
  gross <- 1+past*compound_overnight(fix,start,asof)
  liability <- 1+(past+left)*K
  if (left==0) return(c(price=max(gross-liability,0),se=0))
  # gross*(1+left*R) - liability = gross*left*(R-Krem)
  Krem <- (liability/gross-1)/left
  sim <- lmm_simulate(Frem,left,0,left,vol=vol,rate="rfr",shift=shift,
                      n_paths=12000,steps_per_period=12,antithetic=TRUE,
                      regime=regime,seed=810)
  mc <- gross*unlist(price_caplet_mc(sim,1,Krem))
  if (regime[1]==0) {
    analytic <- gross*price_caplet_black(sim,1,Krem,vol)
    stopifnot(abs(mc[1]-analytic)<5*mc[2]+1e-12)
  }
  mc
}
fix <- estr_fixings()
start <- as.Date("2025-07-01")
end <- as.Date("2025-10-01")
dates <- as.Date(c("2025-07-15","2025-08-15","2025-09-16","2025-10-01"))
run <- function(d,regime) {
  known <- subset(fix,date<d)
  accrued_cap(known,start,d,end,tail(known$estr,1),.019,.2,regime=regime)
}
out <- data.frame(date=dates,t(vapply(as.list(dates),function(d)
  c(base=run(d,c(0,0)),switch=run(d,c(.75,2))),numeric(4)))*1e4)
stopifnot(abs(tail(out$base.price,1)-1e4*as.numeric(end-start)/360*
             max(compound_overnight(fix,start,end)-.019,0))<1e-10)
print(out)
write.csv(out,"validation/accrued.csv",row.names=FALSE)
