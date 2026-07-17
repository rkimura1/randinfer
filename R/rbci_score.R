#' Helper function for rerandtest: bisection method for randomization-based
#' confidence interval
#'
#' This function implements the construction of randomization-based
#' confidence intervals using the bisection algorithm.
#'
#' @inheritParams rerandtest
#' @param trt1 A numeric matrix with \eqn{n} rows (number of subjects) and
#'   \eqn{m} columns (number of re-randomizations),
#'   where each column corresponds to a re-randomized version of `trt0`,
#'   generated internally within [rerandtest()].
#' @param rdist A numeric vector indicating randomization distribution vector,
#'   generated internally within [rerandtest()].
#' @param sobs A numeric value indicating observed test statistic,
#'   computed internally by [rerandtest()].
#' @param se_rdist A numeric vector giving the standard errors of the `sobs`
#'   vector, generated internally within [rerandtest()].
#' @param alpha A numeric value indicating significance level (default = 0.05).
#' @param l_init A numeric value for initial lower bound in bisection method.
#' @param u_init A numeric value for initial upper bound in bisection method.
#' @param maxiter A positive integer specifying the maximum number of
#'   iterations (default is 20).
#' @param print_log Logical; if TRUE, prints iteration logs.
#' @export
rbci_score <- function(trt0, event, time, cform, covdf,
                  res0, rt,
                  alpha = 0.05, l_init, u_init, maxiter = 20,
                  print_log = FALSE) {

  hatbeta <- res0$stat
  sobs <- 0
  m <- length(rt$est_trt1)

  ccov <- as.matrix(covdf[, all.vars(cform), drop = FALSE])
  storage.mode(ccov) <- "double"
  data <- data.frame(time, event, ccov)

  form1full <- as.formula(
    bquote(Surv(time, event) ~ trt1 + .(cform[[2]]))
  )
  ysurv <- Surv(time, event)
  ctrl <- coxph.control(timefix = FALSE)
  init0 <- rep(0, ncol(ccov))
  w1 <- rep(1, length(time))

  # Upper limit of rbci
  l <- l_init
  u <- u_init
  mid_rdist <- rep(NA, m)
  iter1 <- 0
  uconf_log <- list()

  while (abs(u - l) >= 0.001) {
    mid <- (l + u) / 2 - hatbeta
    iter1 <- iter1 + 1
    mid_rdist <- rep(NA, m)

    for (k in 1:m) {
      trt1 <- rt$trt1[,k]
      off <- mid * trt1
      data$trt1 <- trt1

      fit1 <- coxph.fit(
        x = ccov,
        y = ysurv,
        strata = NULL,
        offset = off,
        init = init0,
        control = ctrl,
        weights = w1,
        method = "efron",
        rownames = NULL,
        resid = FALSE
      )

      fits1 <- coxph(
        form1full,
        data = data,
        init = c(trt1 = mid, fit1$coefficients),
        iter.max = 0
      )

      v1 <- fits1$var[1, 1]
      score1 <- colSums(residuals(fits1, type = "score"))

      mid_rdist[k] <- -score1["trt1"] * sqrt(v1)
    }

    mid_pval <- sum((sobs - mid_rdist) >= 0) / m

    uconf_log[[iter1]] <- c(
      l = l, u = u, mid = mid,
      l_pval = NA, u_pval = NA,
      mid_pval = mid_pval
    )

    if (mid_pval < alpha / 2) {
      u <- (l + u) / 2
    } else {
      l <- (l + u) / 2
    }

    if (iter1 == maxiter) {
      break
    }
  }

  upper <- u

  # Lower limit of rbci
  l <- l_init
  u <- u_init
  mid_rdist <- rep(NA, m)
  l_pval <- 1
  u_pval <- 0
  iter2 <- 0
  lconf_log <- list()

  while (abs(u - l) >= 0.001) {
    mid <- (l + u) / 2 - hatbeta
    iter2 <- iter2 + 1
    mid_rdist <- rep(NA, m)

    for (k in 1:m) {
      trt1 <- rt$trt1[,k]
      off <- mid * trt1
      data$trt1 <- trt1

      fit1 <- coxph.fit(
        x = ccov,
        y = ysurv,
        strata = NULL,
        offset = off,
        init = init0,
        control = ctrl,
        weights = w1,
        method = "efron",
        rownames = NULL,
        resid = FALSE
      )

      fits1 <- coxph(
        form1full,
        data = data,
        init = c(trt1 = mid, fit1$coefficients),
        iter.max = 0
      )

      v1 <- fits1$var[1, 1]
      score1 <- colSums(residuals(fits1, type = "score"))
      mid_rdist[k] <- -score1["trt1"] * sqrt(v1)
    }

    mid_pval <- sum((mid_rdist - sobs) >= 0) / m

    lconf_log[[iter2]] <- c(
      l = l, u = u, mid = mid,
      l_pval = NA, u_pval = NA,
      mid_pval = mid_pval
    )

    if (mid_pval > alpha / 2) {
      u <- (l + u) / 2
    } else {
      l <- (l + u) / 2
    }

    if (iter2 == maxiter) {
      break
    }
  }

  lower <- l

  out <- list()
  out$alpha <- alpha
  out$m <- m
  out$estimate <- res0$stat
  out$lower <- lower
  out$upper <- upper
  out$iter1 <- iter1
  out$iter2 <- iter2
  out$lconf_log <- lconf_log
  out$uconf_log <- uconf_log
  out$print_log <- print_log

  class(out) <- "rbci"
  out
}
