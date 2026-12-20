# Run from repository root with Rscript validation/frontier.R
for (file in list.files("R", pattern="\\.R$",full.names=TRUE)) source(file)
x <- readRDS("validation/results/cross_model.rds")
fx <- study_fixture()
ex <- c(5,9,13,17)
P <- lmm_discount_function(fx,fx$P0_fix1)
# Match fixed-strike European prices, including every exercise opportunity.
L <- as.matrix(x$lmm[grep("^euro_",names(x$lmm))])
H <- t(vapply(seq_len(nrow(x$hw_sweep)),function(j) {
  h <- x$hw_sweep[j,]
  vapply(ex,function(e) {
    leg <- lmm_fixed_leg(e,20,fx$deltas,4)
    1e4*hw1f_swaption_jamshidian(P,h$a,h$sigma,fx$T_fix[e],
                                 fx$T_pay[leg$idx],leg$tau,x$strike)
  },numeric(1))
},numeric(4)))
stopifnot(max(abs(H[nrow(H),]-x$hw$euro_jam_bp))<3)
grid <- data.frame(model=rep(c("LMM","HW"),c(nrow(L),nrow(H))),
                   parameter=c(x$lmm$beta,x$hw_sweep$a),
                   price=c(x$lmm$berm_bp,x$hw_sweep$berm_bp),
                   se=c(x$lmm$berm_se_bp,rep(NA,nrow(H))),rbind(L,H))
reference <- L[which(x$lmm$beta==.1),]
grid$error <- apply(abs(sweep(rbind(L,H),2,reference)),1,max)
ranges <- do.call(rbind,lapply(c(.5,1,2,3,5,10),function(tol) {
  a <- subset(grid,error<=tol)
  data.frame(tolerance=tol,LMM=sum(a$model=="LMM"),HW=sum(a$model=="HW"),
             low=min(a$price),high=max(a$price),width=diff(range(a$price)))
}))
stopifnot(all(diff(ranges$width)>=0))
write.csv(grid,"validation/grid.csv",row.names=FALSE)
write.csv(ranges,"validation/ranges.csv",row.names=FALSE)
print(ranges)

# Single hidden layer random-feature network. Fit only the output weights.
policy <- function(s, trained=NULL, neural=TRUE, dates=ex, spread=TRUE) {
  cash <- numeric(s$n_paths)
  fits <- list()
  for (e in rev(dates)) {
    key <- as.character(e)
    z <- .berm_state(s$snapshots[[e]],s$numeraire[,e],s$deltas,e,20,x$strike,4)
    i <- which(z$ex>0)
    if (e!=max(dates)) {
      u <- (z$S-x$strike)/.01
      if (neural) {
        features <- cbind(1,u,(s$snapshots[[e]][,e]-z$S)/.01)
        if (!spread) features[,3] <- 0
        w <- if (is.null(trained)) matrix(rnorm(96),3) else trained[[key]]$w
        design <- cbind(features,tanh(features%*%w))
      } else {
        w <- NULL
        design <- cbind(1,u,u^2,u^3)
      }
      d <- design[i,,drop=FALSE]
      b <- if (is.null(trained)) solve(crossprod(d)+diag(if(neural) .1 else 0,ncol(d)),
                                       crossprod(d,cash[i])) else trained[[key]]$b
      fits[[key]] <- list(w=w,b=b)
      i <- i[z$ex[i]>as.vector(d%*%b)]
    }
    cash[i] <- z$ex[i]
  }
  list(fits=fits,cash=cash)
}
train <- .study_sim(fx,8000,712,antithetic=TRUE)
test <- .study_sim(fx,16000,713,antithetic=TRUE)
set.seed(714)
score <- function(net) policy(test,policy(train,neural=net)$fits,net)$cash
nn <- score(TRUE)
ls <- score(FALSE)
estimate <- function(y) unlist(.lmm_mc_estimate(test,y))*1e4
bench <- price_bermudan_lsm(train,ex,20,x$strike,4)
check <- price_bermudan_lsm(test,ex,20,x$strike,4,bench$policy)
stopifnot(abs(estimate(ls)[1]-1e4*check$price)<1e-7)
scores <- rbind(cubic=estimate(ls),network=estimate(nn),paired_difference=estimate(nn-ls))
print(scores)
write.csv(scores,"validation/policies.csv")
