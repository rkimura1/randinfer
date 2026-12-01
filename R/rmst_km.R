#' @keywords internal
rmst_km <- function(time, event, tau) {
  tmax <- max(time)

  if (tmax < tau && any(event[time == tmax] == 0)) {
    cli::cli_abort(
      "Internal error: the largest observed time is censored before `tau`."
    )
  }

  fit <- survival::survfit(
    Surv(time, event) ~ 1,
    timefix = FALSE
  )

  idx <- fit$time < tau & fit$n.event > 0
  etime <- fit$time[idx]

  if (length(etime) == 0) {
    return(list(rmst = tau, var = 0))
  }

  n_risk <- fit$n.risk[idx]
  n_event <- fit$n.event[idx]
  surv <- fit$surv[idx]

  areas <- c(1, surv) * diff(c(0, etime, tau))
  rmst <- sum(areas)

  # greenwood's variance
  A <- rev(cumsum(rev(areas)))[-1]
  B <- ifelse(
    n_risk == n_event, 0, n_event / (n_risk * (n_risk - n_event))
  )

  list(rmst = rmst, var = sum(A**2 * B))
}
