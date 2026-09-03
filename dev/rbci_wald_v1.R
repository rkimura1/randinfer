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
rbci2 <- function(trt0, event, time, cform, covdf,
                  res0, rt,
                  alpha = 0.05, l_init, u_init, maxiter = 20,
                  print_log = FALSE) {
  shift_ratio <- rt$switch_ratio
  rdist <- rt$est_trt1
  sobs <- res0$z
  m <- length(rdist)

  # Upper limit of rbci
  l <- l_init
  u <- u_init
  u_rdist <- rep(NA, m)
  l_rdist <- rep(NA, m)
  mid_rdist <- rep(NA, m)
  l_pval <- 1
  u_pval <- 0
  iter1 <- 0
  uconf_log <- list()

  ccov <- covdf[, all.vars(cform), drop = FALSE]
  data <- cbind(time, event, trt0, ccov)
  form0 <- as.formula(bquote(Surv(time, event) ~ trt0 + .(cform[[2]])))

  form_nui <- as.formula(
    bquote(Surv(time, event) ~ .(cform[[2]]) + offset(off))
  )

  while (abs(u - l) >= 0.0001) {
    mid <- (l + u) / 2
    iter1 <- iter1 + 1

    data$off <- mid * data$trt0

    fit0nui <- coxph(
      form_nui,
      data = data,
      model = TRUE, x = TRUE, y = TRUE
    )

    fit0 <- coxph(
      form0,
      data = data,
      init = c(trt0 = mid, coef(fit0nui)),
      iter.max = 0,
      model = TRUE, x = TRUE, y = TRUE
    )

    mid_se <- summary(fit0)$coefficients["trt0", "se(coef)"]
    mid_rdist <- (rdist + shift_ratio * mid) / mid_se
    mid_pval <- sum((sobs - mid_rdist) >= 0) / m

    uconf_log[[iter1]] <- c(
      l = l, u = u, mid = mid,
      l_pval = l_pval, u_pval = u_pval,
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
  u_rdist <- rep(NA, m)
  l_rdist <- rep(NA, m)
  mid_rdist <- rep(NA, m)
  l_pval <- 1
  u_pval <- 0
  iter2 <- 0
  lconf_log <- list()

  while (abs(u - l) >= 0.0001) {
    mid <- (l + u) / 2
    iter2 <- iter2 + 1

    data$off <- mid * data$trt0

    fit0nui <- coxph(
      form_nui,
      data = data,
      model = TRUE, x = TRUE, y = TRUE
    )

    fit0 <- coxph(
      form0,
      data = data,
      init = c(trt0 = mid, coef(fit0nui)),
      iter.max = 0,
      model = TRUE, x = TRUE, y = TRUE
    )

    mid_se <- summary(fit0)$coefficients["trt0", "se(coef)"]

    mid_rdist <- (rdist + shift_ratio * mid) / mid_se
    mid_pval <- sum((mid_rdist - sobs) >= 0) / m

    lconf_log[[iter2]] <- c(
      l = l, u = u, mid = mid,
      l_pval = l_pval, u_pval = u_pval,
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
