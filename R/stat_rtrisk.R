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
    robust_score(fit)$zscore
  } else if (config$test == "wald") {
    (fit$est - beta0) / fit$se_robust
  } else if (config$test == "naive") {
    fit$est - beta0
  } else {
    cli::cli_abort("Unsupported test.")
  }
}
