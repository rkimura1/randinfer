#' Internal function to perform stratified weighted log-rank test
#'
#' This function internally uses \link[nph]{logrank.test} to compute
#' the log-rank test statistic based on Fleming–Harrington-type weights.
#' @keywords internal
#' @importFrom nph logrank.test
swlrtest <- function(time, event, group, strata, ns, rho = 0, gamma = 0) {
  wlrs <- rep(0, ns)
  wlrs_var <- rep(0, ns)

  for (k in 1:ns) {
    tmp <- logrank.test(
      time = time[strata == k],
      event = event[strata == k],
      alternative = "greater",
      group = group[strata == k],
      rho = rho,
      gamma = gamma
    )

    wlrs[k] <- sum(tmp$D$w * tmp$D$diff1)
    wlrs_var[k] <- tmp$var
  }
  # In the kth stratum, if n = 1 with only one event, or
  # if n > 1 with no event, both the score and variance are NA.
  score <- sum(wlrs, na.rm = TRUE)
  z <- sum(wlrs, na.rm = TRUE) / sqrt(sum(wlrs_var, na.rm = TRUE))
  out <- list(score = score, z = z)
  out
}
