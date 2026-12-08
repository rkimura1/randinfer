#' @keywords internal
surv_km <- function(time, status) {
  km_time <- sort(unique(time))
  n_risk <- length(time) - findInterval(km_time, sort(time), left.open = TRUE)
  n_event <- tabulate(
    match(time[status == 1], km_time), nbins = length(km_time)
  )
  surv <- cumprod(1 - n_event / n_risk)

  list(
    time = km_time,
    n_risk = n_risk,
    n_event = n_event,
    surv = surv
  )
}
