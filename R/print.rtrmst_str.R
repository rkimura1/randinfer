#' @rdname print_methods
#' @exportS3Method
print.rtrmst_str <- function(x, digits = 3, pdigits = 3, ...) {
  # weights
  if (x$config$weight == "n") {
    w_txt <- "Stratum size"
  } else if (x$config$weight == "invvar") {
    w_txt <- "Inverse variance"
  } else if (x$config$weight == "equal") {
    w_txt <- "Equal"
  } else if (x$config$weight == "mh") {
    w_txt <- "Mantel-Haenszel"
  }

  # stratum-specific estimates
  sub_est <- x$fit_by_stratum$sub_estimate

  scov <- stats::model.frame(x$config$sform, data = x$input$covdf)

  by_stratum <- unique(
    data.frame(
      stratum = x$config$strata,
      scov
    )
  )

  by_stratum <- by_stratum[order(by_stratum$stratum), , drop = FALSE]
  by_stratum$n <- as.integer(
    table(x$config$strata)[as.character(by_stratum$stratum)]
  )
  ws <- x$fit_by_stratum$ws_obs
  by_stratum$weight <- sprintf(
    "%.*f", digits, ws[by_stratum$stratum] / sum(ws)
  )
  by_stratum$estimate <- sprintf("%.*f", digits, sub_est[by_stratum$stratum])

  case <- x$fit_by_stratum$case_obs

  by_stratum$case <- apply(
    case[by_stratum$stratum, , drop = FALSE],
    1,
    function(z) paste0("(", paste(z, collapse = ","), ")")
  )

  by_stratum$stratum <- NULL

  sub_txt <- paste0(
    " By stratum:\n",
    paste(
      utils::capture.output(
        print(by_stratum, row.names = FALSE)
      ),
      collapse = "\n"
    ),
    "\n",
    " Case (arm 0, arm 1):\n",
    "  0 = the largest observed time is greater than or equal to tau\n",
    "  1 = the largest observed time is censored before tau, ",
    "with at least one event\n",
    "  2 = all observations are censored before tau\n",
    "  3 = the largest observed time is an event before tau\n",
    "  4 = no observations in the arm\n"
  )

  # analysis-specific information
  method_txt <- if (identical(x$config$method, "km")) {
    "Kaplan-Meier integration"
  } else {
    "IPCW regression"
  }

  analysis_txt <- paste0(
    "Stratified pooled dRMST\n",
    " Estimation method: ", method_txt, "\n",
    sprintf(" Truncation time (tau): %g\n", x$config$tau),
    " Weighting method: ", w_txt
  )

  print_rt(
    x = x,
    digits = digits,
    pdigits = pdigits,
    analysis = analysis_txt,
    extra_txt = sub_txt
  )

  # RMST tail handling
  cat(" RMST tail handling for each arm:\n")

  if (x$config$tail_obs["case1"] == x$config$tail_obs["case2"]) {
    cat("  Observed dataset:", x$config$tail_obs["case1"], "\n")
  } else {
    cat("  Observed dataset:\n")
    cat("   Case 1:", x$config$tail_obs["case1"], "\n")
    cat("   Case 2:", x$config$tail_obs["case2"], "\n")
  }

  if (x$config$tail_rerand["case1"] == x$config$tail_rerand["case2"]) {
    cat("  Randomization distribution:",
        x$config$tail_rerand["case1"], "\n")
  } else {
    cat("  Randomization distribution:\n")
    cat("   Case 1:", x$config$tail_rerand["case1"], "\n")
    cat("   Case 2:", x$config$tail_rerand["case2"], "\n")
  }

  invisible(x)
}
