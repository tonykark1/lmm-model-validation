# From repository root: Rscript validation/g2/run.R
for (file in list.files("R", pattern="[.]R$", full.names=TRUE)) source(file)
source("validation/g2/g2.R")
ref <- readRDS("validation/results/cross_model.rds")
fx <- study_fixture()
P0 <- lmm_discount_function(fx, fx$P0_fix1)
ex <- ref$targets$Te
pay <- c(ex[-1], tail(fx$T_pay,1))
tau <- pay-ex
K <- ref$strike
hw <- ref$hw
euro <- function(m, order=32L) vapply(ex, function(t) {
  j <- pay > t
  g2_european(m,P0,t,pay[j],tau[j],K,order)*1e4
}, numeric(1))

one <- g2_model(hw$a,0.2,hw$sigma,0,0)
target <- hw$euro_jam_bp
stopifnot(max(abs(euro(one)-target)) < 1e-7)
# Fix speeds and correlation. Fit only the two diffusion scales in price space.
model <- function(p) g2_model(0.1,0.8,p[1],p[2],-0.65)
fit <- optim(c(0.006,0.02),function(p) sum((euro(model(p))-target)^2),
             method="L-BFGS-B",lower=c(0.0001,0.0001),upper=c(0.1,0.1),
             control=list(ndeps=c(1e-7,1e-7)))
stopifnot(fit$convergence == 0)
two <- model(fit$par)
stopifnot(max(abs(euro(two)-euro(two,64))) < 1e-5,
          max(abs(euro(two)-euro(g2_model(0.8,0.1,fit$par[2],fit$par[1],-0.65)))) < 1e-5)
check <- function(m) {
  r <- g2_bermudan(m,P0,ex,pay,tau,K)
  stopifnot(all(abs(r$european-euro(m)/1e4) < 5*r$european_se),
            r$price + 5*r$se >= max(euro(m))/1e4)
  c(price_bp=r$price*1e4, se_bp=r$se*1e4, max_euro_error_bp=max(abs(euro(m)-target)))
}
results <- rbind(HW_limit=check(one), G2=check(two))
stopifnot(abs(results[1,1]-hw$berm_bp) < 5*results[1,2]+1)
print(fit$par)
print(data.frame(expiry=ex, HW_bp=target, G2_bp=euro(two)))
print(hw$berm_bp)
print(results)
model4 <- function(p) g2_model(p[3],p[4],p[1],p[2],-0.65)
f <- optim(c(fit$par,0.1,0.8),function(p) sum((euro(model4(p))-target)^2),
             method="L-BFGS-B",lower=c(0.0001,0.0001,0.01,0.55),upper=c(0.1,0.1,0.35,2),
             control=list(parscale=c(.01,.01,1,1),ndeps=rep(1e-5,4)))
stopifnot(f$convergence == 0)
print(f$par)
print(check(model4(f$par)))
