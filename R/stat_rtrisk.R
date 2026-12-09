#' @keywords internal
stat_rtrisk <- function(arm, beta0, input, config, pred_nc = NULL) {
  fit <- risk(
    arm = arm,
    beta0 = if (config$test == "score") beta0 else NULL,
    response = input$response,
    covdf = input$covdf,
    effect = config$effect,
    cform = config$cform,
    pred_nc = pred_nc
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
