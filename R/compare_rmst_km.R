#' @keywords internal
compare_rmst_km <- function(time, event, arm, tau) {
  fit1 <- rmst_km(time[arm == 1], event[arm == 1], tau)
  fit0 <- rmst_km(time[arm == 0], event[arm == 0], tau)

  list(
    est = fit1$rmst - fit0$rmst,
    var = fit1$var + fit0$var,
    fit = list(
      "0" = fit0,
      "1" = fit1
    )
  )
}
