#' @keywords internal
calcghat <- function(time, event, y_tau) {
  fit_g <- surv_km(time = time, status = 1 - event)

  km_index <- findInterval(
    y_tau,
    fit_g$time,
    left.open = TRUE
  )

  ghat <- c(1, fit_g$surv)[km_index + 1]

  km_time <- fit_g$time
  n_risk <- fit_g$n_risk
  n_cens <- fit_g$n_event

  list(
    ghat = ghat,
    km_time = km_time,
    n_risk = n_risk,
    n_cens = n_cens
  )
}
