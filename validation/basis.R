# Single coupon under its OIS payment-date forward measure.
# Normal OIS forward plus correlated normal additive term basis.
basis_check <- function(rho, basis_vol=.0015, n=100000) {
  stopifnot(abs(rho)<=1,basis_vol>=0)
  set.seed(899)
  z <- rnorm(n)
  spread <- .002+basis_vol*(rho*z+sqrt(1-rho^2)*rnorm(n))
  projected <- .03+.006*z+spread
  value <- 1e4*.5*exp(-.03*1.5)*pmax(projected-.032,0)
  vol <- sqrt(.006^2+basis_vol^2+2*rho*.006*basis_vol)
  exact <- 1e4*.5*exp(-.03*1.5)*vol/sqrt(2*pi)
  se <- sd(value)/sqrt(n)
  stopifnot(abs(mean(value)-exact)<5*se)
  data.frame(rho,basis_vol,mc_bp=mean(value),se_bp=se,analytic_bp=exact)
}
result <- rbind(basis_check(0,0),do.call(rbind,lapply(c(-.75,0,.75),basis_check)))
print(result)
write.csv(result,"validation/basis.csv",row.names=FALSE)
