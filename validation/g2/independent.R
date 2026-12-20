source("validation/g2/run.R")
write.csv(data.frame(time=c(0,ex,tail(pay,1)),df=c(1,P0(c(ex,tail(pay,1))))),
 "validation/g2/curve.csv",row.names=FALSE)
write.csv(data.frame(strike=K,sigma=fit$par[1],eta=fit$par[2],bp=euro(two)),
 "validation/g2/target.csv",row.names=FALSE)
write.csv(results,"validation/g2/mc.csv")
