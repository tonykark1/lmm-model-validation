source("validation/frontier.R")
runs <- do.call(rbind,lapply(1:12,function(j){
  train <- .study_sim(fx,8000,900+3*j,antithetic=TRUE)
  test <- .study_sim(fx,16000,901+3*j,antithetic=TRUE)
  set.seed(902+3*j)
  evaluate <- function(net) policy(test,policy(train,neural=net)$fits,net)$cash
  a <- evaluate(TRUE)
  b <- evaluate(FALSE)
  set.seed(902+3*j)
  same <- policy(test,policy(train,spread=FALSE)$fits,spread=FALSE)$cash
  bp <- function(y) .lmm_mc_estimate(test,y)$price*1e4
  data.frame(split=j,network=bp(a),cubic=bp(b),difference=bp(a-b),same_input=bp(same-b))
}))
write.csv(runs,"validation/repeats.csv",row.names=FALSE)
print(runs)
print(t.test(runs$difference))
print(t.test(runs$same_input))
