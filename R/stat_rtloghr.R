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
    s <- score(fit)
    s$score / s[[paste0("se_", config$se_type)]]
  } else if (config$test == "wald") {
    (fit$est - beta0) / fit[[paste0("se_", config$se_type)]]
  } else if (config$test == "naive") {
    fit$est - beta0
  } else {
    cli::cli_abort("Unsupported test.")
  }

}
