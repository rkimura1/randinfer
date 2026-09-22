#' @keywords internal
stat_rtrmst <- function(arm, beta0, input, config, handling) {
  check0 <- check_rmst(
    arm = arm,
    time = input$time,
    event = input$event,
    tau = config$tau,
    handling = handling
  )

  fit <- ipcw(
    arm = arm,
    time = check0$time,
    event = check0$event,
    beta0 = if (config$test == "score") beta0 else NULL,
    covdf = input$covdf,
    tau = check0$tau,
    estimand = config$estimand,
    by_arm = config$by_arm,
    cform = config$cform,
    timefix = config$timefix
  )

  if (config$test == "score") {
    robust_score(fit)$zscore
  } else if (config$test == "wald") {
    (fit$est - beta0) / fit$se
  } else if (config$test == "naive") {
    fit$est - beta0
  } else {
    cli::cli_abort("Unsupported test.")
  }

}
