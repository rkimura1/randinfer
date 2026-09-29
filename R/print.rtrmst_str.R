#' @rdname print_methods
#' @exportS3Method
print.rtrmst_str <- function(x, digits = 3, ...) {
  ## weights
  if (x$config$weight == "n") {
    w_txt <- "Stratum size"
  } else if (x$config$weight == "invvar") {
    w_txt <- "Inverse variance"
  } else if (x$config$weight == "equal") {
    w_txt <- "Equal"
  } else if (x$config$weight == "mh") {
    w_txt <- "Mantel-Haenszel"
  }

  ## stratum-specific estimates
  sub_est <- x$fit_by_stratum$sub_estimate

  ccov <- x$input$covdf[, all.vars(x$config$cform), drop = FALSE]

  by_stratum <- unique(
    data.frame(
      stratum = x$config$strata,
      ccov
    )
  )

  by_stratum <- by_stratum[order(by_stratum$stratum), , drop = FALSE]
  by_stratum$n <- as.integer(
    table(x$config$strata)[as.character(by_stratum$stratum)]
  )
  ws <- x$fit_by_stratum$ws_obs
  by_stratum$weight <- ws[by_stratum$stratum] / sum(ws)
  by_stratum$estimate <- sub_est[by_stratum$stratum]
  by_stratum$stratum <- NULL

  sub_txt <- paste0(
    " By stratum:\n",
    paste(
      utils::capture.output(
        print(by_stratum, digits = digits, row.names = FALSE)
      ),
      collapse = "\n"
    ),
    "\n"
  )

  ## analysis-specific information
  analysis_txt <- paste0(
    "Stratified pooled dRMST\n",
    sprintf(" Truncation time (tau): %.1f\n", x$config$tau),
    " Weighting method: ", w_txt
  )

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis_txt,
    extra_txt = sub_txt
  )

  ## censoring handling
  cat(" Handling rule for non-estimable cases:\n")
  cat("  Observed dataset:", x$config$handling_obs, "\n")
  cat("  Re-randomized datasets:", x$config$handling_rerand, "\n")

  invisible(x)
}
