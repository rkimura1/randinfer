#' Internal function to perform stratified maxcombo test
#'
#' This function internally uses \link[nph]{logrank.test}
#' to compute the log-rank test statistic
#' based on Fleming–Harrington-type weights.
#' @keywords internal
#' @importFrom nph logrank.test
mctest <- function(time, event, group, rho = c(0, 1, 1, 0), alternative,
                   gamma = c(0, 0, 1, 1), strata = NULL, ns = NULL) {
  k <- length(rho)
  zvec <- rep(0, k)

  if (is.null(strata)) {
    for (i in 1:k) {
      zvec[i] <- logrank.test(
        time = time, event = event, group = group,
        alternative = alternative, # z-value does not change
        rho = rho[i],
        gamma = gamma[i]
      )$test$z
    }
  }

  if (!is.null(strata)) {
    for (i in 1:k) {
      zvec[i] <- swlrtest(
        time = time, event = event, group = group,
        strata = strata, ns = ns, rho = rho[i], gamma = gamma[i]
      )$z
    }
  }
  # When there is only one event, for example, some elements of Z may be NA.
  if (!anyNA(zvec)) {
    if (alternative == "two.sided") {
      mcz <- zvec[which.max(abs(zvec))]
    }
    if (alternative == "greater") {
      mcz <- max(zvec)
    }
    if (alternative == "less") {
      mcz <- min(zvec)
    }

    out <- list(mcz = mcz, zvec = zvec)
  } else {
    out <- list(mcz = NA, zvec = rep(NA, k))
  }

  out
}
