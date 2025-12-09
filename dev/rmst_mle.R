
time <- c(1, 2)
censor <- c(1, 1)

ll <- function(par, time, censor) {
  shape <- exp(par[1])
  scale <- exp(par[2])

  logf <- dweibull(time, shape = shape, scale = scale, log = TRUE)
  logs <- log(1 - pweibull(time, shape = shape, scale = scale))
  logs <- pweibull(time, shape = shape, scale = scale,
                   lower.tail = FALSE, log.p = TRUE)

  # minus log-likelihood
  -sum(censor * logs + (1 - censor) * logf)
}

# 初期値
start <- c(0, 0)

fit <- optim(
  par = start,
  fn  = ll,
  time = time,
  censor = censor,
  method = "BFGS",
  hessian = TRUE,
  control = list(maxit = 100)
)

fit
fit$par

det(fit$hessian)
solve(fit$hessian)




# convergence=1 (未収束パターン)
ll_diverge <- function(par) {
  x <- par[1]
  return(x^2 + 1)
}

test <- optim(
  par = 10,
  fn  = ll_diverge,
  method = "BFGS",
  hessian = TRUE,
  control = list(maxit = 1)   # ← 超重要：強制的に打ち切る
)

test$hessian



