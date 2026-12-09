#' @keywords internal
stat_rtrmst <- function(arm, beta0, input, config, tail) {
  check0 <- prepare_rmst(
    arm = arm,
    time = input$time,
    event = input$event,
    tau = config$tau,
    tail = tail,
    timefix = config$timefix
  )

  if (any(check0$case == 4)) {
    cli::cli_abort(
      "In the randomization distribution, an empty arm was encountered."
    )
  }

  if (tail["case2"] == "none" && any(check0$case == 2)) {
    cli::cli_abort(c(
      paste(
        "In the randomization distribution,",
        "all observations in at least one arm are censored before `tau`."
      ),
      "i" = "Consider using a smaller `tau` or specifying `tail_rerand`."
    ))
  }

  fit <- ipcw(
    arm = arm,
    time = check0$time,
    event = check0$event,
    beta0 = if (config$test == "score") beta0 else NULL,
    covdf = input$covdf,
    tau = check0$tau,
    effect = config$effect,
    by_arm = config$by_arm,
    cform = config$cform
  )

  if (config$test == "score") {
    s <- score(fit)
    s$score / s[[paste0("se_", config$se_type)]]
  } else if (config$test == "wald") {
    (fit$est - beta0) / fit$se_robust
  } else if (config$test == "naive") {
    fit$est - beta0
  } else {
    cli::cli_abort("Unsupported test.")
  }
}
