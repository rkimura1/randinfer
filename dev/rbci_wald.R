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
rbci <- function(trt0, res0, rt, use_z = TRUE, shift_adj = TRUE,
                 denom_se = c("se_obs", "se_rdist"),
                 alpha = 0.05, l_init, u_init, maxiter = 20,
                 print_log = FALSE) {
  denom_se <- match.arg(denom_se)
  shift_ratio <- if (isTRUE(shift_adj)) rt$switch_ratio else 1

  if (isTRUE(use_z)){
    sobs <- res0$z
    rdist <- rt$z_trt1

    if (denom_se == c("se_obs")) {
      shift_scale <- shift_ratio / res0$se
    }
    else if (denom_se == c("se_rdist")) {
      shift_scale <- shift_ratio / rt$se_trt1
    }
  } else {
    sobs <- res0$stat
    rdist <- rt$est_trt1
    shift_scale <- shift_ratio
  }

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


  while (abs(l_pval - u_pval) >= 0.1 * alpha / 2) {
    mid <- (l + u) / 2
    iter1 <- iter1 + 1
    u_rdist <- rdist + shift_scale * u
    l_rdist <- rdist + shift_scale * l
    mid_rdist <- rdist + shift_scale * mid
    u_pval <- sum((sobs - u_rdist) >= 0) / m
    l_pval <- sum((sobs - l_rdist) >= 0) / m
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

  while (abs(u_pval - l_pval) >= 0.1 * alpha / 2) {
    mid <- (l + u) / 2
    iter2 <- iter2 + 1
    u_rdist <- rdist + shift_scale * u
    l_rdist <- rdist + shift_scale * l
    mid_rdist <- rdist + shift_scale * mid
    u_pval <- sum((u_rdist - sobs) >= 0) / m
    l_pval <- sum((l_rdist - sobs) >= 0) / m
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
  out$use_z <- use_z
  out$shift_adj <- shift_adj
  out$denom_se <- denom_se

  class(out) <- "rbci"
  out
}
