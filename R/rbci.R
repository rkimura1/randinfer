#' Helper function for rerandtest: bisection method for randomization-based confidence interval
#'
#' This function implements the construction of randomization-based
#' confidence intervals using the bisection algorithm.
#' @param trt0 A numeric vector indicating the treatment assignment (test:\code{1} vs cont:\code{0}).
#' @param trt1 A numeric matrix with \eqn{n} rows (number of subjects) and
#'   \eqn{m} columns (number of re-randomizations),
#'   where each column corresponds to a re-randomized version of `trt0`,
#'   generated internally within [rerandtest()].
#' @param rdist A numeric vector indicating randomization distribution vector,
#'   generated internally within [rerandtest()].
#' @param sobs A numeric value indicating observed test statistic, computed internally by [rerandtest()].
#' @param alpha A numeric value indicating significance level (default = 0.05).
#' @param l.init A numeric value for initial lower bound in bisection method.
#' @param u.init A numeric value for initial upper bound in bisection method.
#' @param maxiter A positive integer specifying the maximum number of iterations (default is 20).
#' @param print.log Logical; if TRUE, prints iteration logs.
#' @export
rbci <- function(trt0, trt1, rdist, sobs, alpha=0.05, l.init, u.init, maxiter=20, print.log=FALSE){
  m <- length(rdist)
  chg_ratio <- apply(trt1, 2, function(x){
    sumx <- sum(x)
    sum(x - trt0 == 1)/sumx + sum(x - trt0 == -1)/(length(trt0) - sumx)
  })

  # Upper limit of rbci
  l <- l.init
  u <- u.init
  u.rdist <- rep(NA, m)
  l.rdist <- rep(NA, m)
  mid.rdist <- rep(NA, m)
  l.pval <- 1
  u.pval <- 0
  iter1 <- 0
  uconf.log <- list()

  while (abs(l.pval - u.pval) >= 0.1*alpha/2) {
    mid <- (l+u)/2
    iter1 <- iter1 + 1
    u.rdist <- rdist + chg_ratio*u
    l.rdist <- rdist + chg_ratio*l
    mid.rdist <- rdist + chg_ratio*mid
    u.pval <- sum((sobs - u.rdist) >= 0) / m
    l.pval <- sum((sobs - l.rdist) >= 0) / m
    mid.pval <- sum((sobs - mid.rdist) >= 0) / m

    uconf.log[[iter1]] <- c(l=l, u=u, mid = mid,
                               l.pval = l.pval, u.pval = u.pval,
                               mid.pval = mid.pval)

    if (mid.pval < alpha/2) {
      u <- (l + u)/2
    } else {
      l <- (l + u)/2
    }

    if (iter1 == maxiter - 1) {
      break
    }
  }

  iter1 <- iter1 + 1
  upper <- (l+u)/2

  uconf.log[[iter1]] <- c(l=l, u=u, mid = mid,
                          l.pval = l.pval, u.pval = u.pval,
                          mid.pval = mid.pval)

  #Lower limit of rbci
  l <- l.init
  u <- u.init
  u.rdist <- rep(NA, m)
  l.rdist <- rep(NA, m)
  mid.rdist <- rep(NA, m)
  l.pval <- 1
  u.pval <- 0
  iter2 <- 0
  lconf.log <- list()

  while (abs(u.pval - l.pval) >= 0.1*alpha/2) {
    mid <- (l+u)/2
    iter2 <- iter2 + 1
    u.rdist <- rdist + chg_ratio*u
    l.rdist <- rdist + chg_ratio*l
    mid.rdist <- rdist + chg_ratio*mid
    u.pval <- sum((u.rdist - sobs) >= 0) / m
    l.pval <- sum((l.rdist - sobs) >= 0) / m
    mid.pval <- sum((mid.rdist - sobs) >= 0) / m

    lconf.log[[iter2]] <- c(l=l, u=u, mid = mid,
                               l.pval = l.pval, u.pval = u.pval,
                               mid.pval = mid.pval)

    if (mid.pval > alpha/2) {
      u <- (l + u)/2
    } else {
      l <- (l + u)/2
    }

    if (iter2 == maxiter - 1) {
      break
    }
  }

  iter2 <- iter2 + 1
  lower <- (l+u)/2

  lconf.log[[iter2]] <- c(l=l, u=u, mid = mid,
                             l.pval = l.pval, u.pval = u.pval,
                             mid.pval = mid.pval)

  result <- list()
  result$alpha <- alpha
  result$m <- m
  result$chg_ratio <- chg_ratio
  result$lower <- lower
  result$upper <- upper
  result$iter1 <- iter1
  result$iter2 <- iter2
  result$lconf.log <- lconf.log
  result$uconf.log <- uconf.log
  result$print.log <- print.log

  class(result) <- "rbci"
  result
}
