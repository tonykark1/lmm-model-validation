test_that("static variance mixture matches two Black prices and zero is inert", {
  run <- function(r, rate="term") lmm_simulate(.03,.25,1,1.25,vol=.3,
    n_paths=24000L,seed=23,antithetic=TRUE,regime=r,rate=rate)
  expect_identical(run(c(0,0))$fixings,run(c(0,4))$fixings)
  expect_error(run(c(1,1)))
  for (rate in c("term","rfr")) {
    s <- run(c(.65,0),rate)
    mc <- price_caplet_mc(s,1,.03)
    target <- mean(vapply(.3*sqrt(c(.35,1.65)),function(v)
      price_caplet_black(s,1,.03,v), numeric(1)))
    expect_lt(abs(mc$price-target),5*mc$se)
  }
  s <- run(c(.5,1))
  expect_error(bermudan_upper_bound_ab(s,NULL,NULL,vol=.3),"restart")
  expect_lt(abs(mean(s$fixings)-.03),.0004)
})
