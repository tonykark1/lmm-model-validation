# Constant-parameter G2++ payer options on a single curve. Times in years.
g2_model <- function(a, b, sigma, eta, rho) {
  stopifnot(length(c(a,b,sigma,eta,rho)) == 5L, all(is.finite(c(a,b,sigma,eta,rho))),
            a > 0, b > 0, sigma > 0, eta >= 0, abs(rho) < 1)
  list(k = c(a,b), diffusion = matrix(c(sigma^2, rep(rho*sigma*eta,2), eta^2),2))
}

g2_B <- function(k, t) -expm1(-k*t)/k
g2_cov <- function(model, t) model$diffusion * g2_B(outer(model$k, model$k, "+"), t)

g2_check <- function(P0, ex_t, pay_t, tau, K) {
  stopifnot(length(K) == 1, K >= 0, length(ex_t) > 0, length(pay_t) == length(tau),
            length(tau) > 0, all(is.finite(c(ex_t,pay_t,tau,K))), all(tau > 0),
            all(diff(ex_t) > 0), all(diff(pay_t) > 0), min(ex_t) > 0,
            all(ex_t %in% c(ex_t[1], pay_t)), ex_t[1] < pay_t[1],
            max(ex_t) < max(pay_t), all(P0(c(ex_t,pay_t)) > 0))
}

# Condition on the second Gaussian shock under the expiry measure.
# Each coupon bond decreases in the remaining independent shock.
g2_european <- function(model, P0, Te, pay_t, tau, K, order = 32L) {
  stopifnot(length(Te) == 1L, order >= 2L)
  g2_check(P0, Te, pay_t, tau, K)
  V <- g2_cov(model, Te)
  sy <- sqrt(V[2,2])
  l <- if (sy > 0) V[1,2]/sy else 0
  Bx <- g2_B(model$k[1], pay_t-Te)
  u <- Bx * sqrt(V[1,1]-l^2)
  v <- Bx*l + g2_B(model$k[2], pay_t-Te)*sy
  cf <- K*tau
  cf[length(cf)] <- cf[length(cf)] + 1
  base <- cf * P0(pay_t) / P0(Te)
  # Golub-Welsch quadrature for a standard normal
  j <- seq_len(order-1L)
  J <- matrix(0, order, order)
  J[cbind(j,j+1L)] <- sqrt(j)
  q <- eigen(J+t(J), symmetric=TRUE)
  price <- vapply(q$values, function(z) {
    w <- base * exp(-v*z-v^2/2)
    root <- uniroot(function(x) sum(w*exp(-u*x-u^2/2))-1,
                    c(-10,10), extendInt="downX", tol=1e-12)$root
    pnorm(-root) - sum(w*pnorm(-root-u))
  }, numeric(1))
  P0(Te) * sum(price*q$vectors[1,]^2)
}

# Exact joint simulation of centered OU states under the final bond measure.
# The terminal-bond-normalized exercise payoffs already include P(0,T).
g2_bermudan <- function(model, P0, ex_t, pay_t, tau, K, n_train=30000L,
                        n_test=60000L, seed=41L) {
  g2_check(P0, ex_t, pay_t, tau, K)
  stopifnot(n_train >= 10, n_test >= 2, n_train == as.integer(n_train),
            n_test == as.integer(n_test))
  set.seed(seed)
  n <- n_train + n_test
  train <- seq_len(n_train)
  test <- n_train + seq_len(n_test)
  state <- matrix(0,n,2)
  basis <- payoff <- vector("list",length(ex_t))
  Tn <- max(pay_t)
  prev <- 0
  for (i in seq_along(ex_t)) {
    t <- ex_t[i]
    dt <- t-prev
    V <- g2_cov(model,t)
    e <- eigen(g2_cov(model,dt), symmetric=TRUE)
    L <- e$vectors %*% diag(sqrt(pmax(e$values,0)))
    state <- sweep(state,2,exp(-model$k*dt),"*") + matrix(rnorm(2*n),n) %*% t(L)
    prev <- t
    discount <- function(U) {
      d <- g2_B(model$k,Tn-t) - g2_B(model$k,U-t)
      P0(U)*exp(drop(state %*% d) - sum(d*(V %*% d))/2)
    }
    value <- discount(t) - P0(Tn)
    for (j in which(pay_t > t)) value <- value - K*tau[j]*discount(pay_t[j])
    payoff[[i]] <- pmax(value,0)
    x <- state[,1]/sqrt(V[1,1])
    y <- if (V[2,2]>0) state[,2]/sqrt(V[2,2]) else rep(0,n)
    basis[[i]] <- cbind(1,x,y,x*y,x*x,y*y,x^3,y^3,x*x*y,x*y*y)
  }
  cash <- payoff[[length(ex_t)]]
  for (i in rev(seq_len(length(ex_t)-1L))) {
    itm <- train[payoff[[i]][train]>0]
    X <- basis[[i]]
    if (length(itm) <= ncol(X)) next
    coef <- lm.fit(X[itm,,drop=FALSE],cash[itm])$coefficients
    coef[is.na(coef)] <- 0
    exercise <- payoff[[i]] > pmax(0,drop(X %*% coef))
    cash[exercise] <- payoff[[i]][exercise]
  }
  list(price=mean(cash[test]), se=sd(cash[test])/sqrt(n_test),
       european=vapply(payoff,function(p) mean(p[test]),numeric(1)),
       european_se=vapply(payoff,function(p) sd(p[test])/sqrt(n_test),numeric(1)))
}
