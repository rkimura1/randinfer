#' @keywords internal
stat_rtrmst_str <- function(arm, beta0, input, config, tail) {
  fit <- rmst_str(
    arm = arm,
    time = input$time,
    event = input$event,
    beta0 = if (config$test == "score") beta0 else NULL,
    strata = config$strata,
    ns = config$nstrata,
    tau = config$tau,
    weight = config$weight,
    tail = tail,
    timefix = config$timefix,
    method = config$method
  )

  if (all(fit$nlos > 0)) {
    cli::cli_abort(
      "No strata are available when constructing the randomization distribution."
    )
  }

  if (config$test == "score") {
    stat <- fit$zscore
  } else if (config$test == "wald") {
    stat <- (fit$est - beta0) / fit$se
  } else if (config$test == "naive") {
    stat <- fit$est - beta0
  } else {
    cli::cli_abort("Unsupported test.")
  }

  list(
    stat = stat,
    ws = fit$ws,
    nlos = fit$nlos,
    case = fit$case
  )
}
