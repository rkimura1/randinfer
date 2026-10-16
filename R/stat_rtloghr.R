#' @keywords internal
stat_rtloghr <- function(arm, beta0, input, config) {
  fit <- cox(
    arm = arm,
    beta0 = if (config$test == "score") beta0 else NULL,
    time = input$time,
    event = input$event,
    covdf = input$covdf,
    cform = config$cform,
    strat = config$strat,
    strata = config$strata,
    ties = config$ties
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
