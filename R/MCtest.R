#' Internal function to perform stratified maxcombo test.
#' This function internally uses \link[nph]{logrank.test} to compute the log-rank test statistic
#' based on Fleming–Harrington-type weights.
#' @keywords internal
#' @importFrom nph logrank.test
MCtest <- function (time, event, group, rho = c(0, 1, 1, 0),
                    gamma = c(0, 0, 1, 1), strata=NULL, ns=NULL){
  k <- length(rho)
  zvec <- rep(0, k)

  if (is.null(strata)) {
    for (i in 1:k) {
      zvec[i] <- logrank.test(time = time, event = event, group = group,
                              alternative = "greater", rho = rho[i],
                              gamma = gamma[i])$test$z
    }
  }

  if (!is.null(strata)) {
    for (i in 1:k) {
      zvec[i] <- swlrtest(time = time, event = event, group = group,
                          strata=strata, ns=ns, rho = rho[i], gamma = gamma[i])$z
    }
  }
  # When there is only one event, for example, some elements of Z may be NA.
  if (!anyNA(zvec)){
    # two.sided
    maxz2 <- max(abs(zvec))
    low2 = -rep(maxz2, k)
    up2 = rep(maxz2, k)

    # one.sided (greater)
    maxz1 <- max(zvec)
    low1 = rep(-Inf, k)
    up1 = rep(maxz1, k)

    # z for 2-sided
    which.maxz <- zvec[which.max(abs(zvec))]
    # z for 1-sided (alternative is greater)
    maxz <- max(zvec)

    out = list(maxz2 = which.maxz, maxz1 = maxz, zvec = zvec)

  } else{
    out = list(maxz2 = NA, maxz1 = NA, zvec = rep(NA, k))
  }

  out
}
