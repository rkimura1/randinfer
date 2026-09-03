#' @keywords internal
calcghat <- function(time, event, y_tau, timefix = TRUE) {
  fit_g <- survival::survfit(
    Surv(time, 1 - event) ~ 1,
    timefix = timefix
  )

  km_index <- findInterval(
    y_tau,
    fit_g$time,
    left.open = TRUE
  )

  ghat <- c(1, fit_g$surv)[km_index + 1]

  km_time <- fit_g$time
  n_risk <- fit_g$n.risk
  n_cens <- fit_g$n.event

  list(
    ghat = ghat,
    km_time = km_time,
    n_risk = n_risk,
    n_cens = n_cens
  )
}
