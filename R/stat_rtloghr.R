#' @keywords internal
stat_rtloghr <- function(arm, beta0, input, config, coef_nc = NULL) {
  fit <- cox(
    arm = arm,
    beta0 = if (config$test == "score") beta0 else NULL,
    time = input$time,
    event = input$event,
    covdf = input$covdf,
    cform = config$cform,
    ties = config$ties,
    timefix = config$timefix,
    coef_nc = coef_nc
  )

  if (config$test == "score") {
    robust_score(fit)$zscore
  } else if (config$test == "wald") {
    (fit$est - beta0) / fit$se_robust
  } else if (config$test == "naive") {
    fit$est - beta0
  } else {
    cli::cli_abort("Unsupported test.")
  }

}
