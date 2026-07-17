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
checkmono <- function(trt0, event, time, cform, covdf, alpha = 0.05,
                  res0, rt, l=-5, u=5, by=0.1) {
  sobs <- res0$z
  shift_ratio <- rt$switch_ratio
  rdist <- rt$est_trt1
  m <- length(rdist)

  ccov <- covdf[, all.vars(cform), drop = FALSE]
  data <- cbind(time, event, trt0, ccov)
  form0 <- as.formula(bquote(Surv(time, event) ~ trt0 + .(cform[[2]])))
  form_nui <- as.formula(
    bquote(Surv(time, event) ~ .(cform[[2]]) + offset(off))
  )

  theta_grid <- seq(l, u, by = by)
  leng <- length(theta_grid)
  lower_pval <- rep(NA_real_, leng)
  upper_pval <- rep(NA_real_, leng)
  theta_se   <- rep(NA_real_, leng)

  for (k in seq_along(theta_grid)) {
    theta <- theta_grid[k]
    data$off <- theta * data$trt0

    fit0nui <- coxph(
      form_nui,
      data = data,
      model = TRUE, x = TRUE, y = TRUE
    )

    fit0 <- coxph(
      form0,
      data = data,
      init = c(trt0 = theta, coef(fit0nui)),
      iter.max = 0,
      model = TRUE, x = TRUE, y = TRUE
    )

    theta_se[k] <- summary(fit0)$coefficients["trt0", "se(coef)"]

    theta_rdist <- (rdist + shift_ratio * theta) / theta_se[k]
    lower_pval[k] <- sum((sobs - theta_rdist) >= 0) / m
    upper_pval[k] <- sum((theta_rdist - sobs) >= 0) / m
  }

  par(mfrow = c(2, 2))

  plot(theta_grid, lower_pval,
       xlab = "theta_grid",
       ylab = "lower_pval",
       type = "l")
  abline(h = alpha/2, lty = 2)


  plot(theta_grid, theta_se,
       xlab = "theta_grid",
       ylab = "theta_se",
       type = "l")


  plot(theta_grid, upper_pval,
       xlab = "theta_grid",
       ylab = "upper_pval",
       type = "l")
  abline(h = alpha/2, lty = 2)

  theta_eff <- theta_grid / theta_se
  plot(theta_grid, theta_eff,
       type="l",
       xlab="theta",
       ylab="theta/SE(theta)")
  abline(h=0, lty=2)


  out <- list(
    alpha = alpha,
    theta_grid = theta_grid,
    theta_se = theta_se,
    ztheta = theta_eff,
    lower_pval = lower_pval,
    upper_pval = upper_pval
  )
  class(out) <- "checkmono"
  out
}
