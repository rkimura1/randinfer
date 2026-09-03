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
  sub_txt <- ""

  for (i in seq_along(sub_est)) {
    val_txt <- if (is.na(sub_est[i])) {
      "NA"
    } else {
      sprintf("%.3f", sub_est[i])
    }

    sub_txt <- paste0(
      sub_txt,
      sprintf(
        "  Stratum %d estimate: %s\n",
        i, val_txt
      )
    )
  }

  if (any(is.na(sub_est))) {
    sub_txt <- paste0(
      sub_txt,
      " Note: one treatment arm had no subjects in at least one stratum.\n"
    )
  }

  ## analysis-specific information
  analysis_txt <- paste0(
    "Stratified pooled dRMST\n",
    sprintf(" Truncation time (tau): %.1f\n", x$config$tau),
    " Weights: ", w_txt, "\n",
    " Analysis strata: ",
    paste(deparse(x$config$cform), collapse = " "),
    "\n",
    sub_txt
  )

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis_txt
  )

  ## censoring handling
  cat(" Handling rule for non-estimable cases:\n")
  cat("  Observed dataset:", x$config$handling_obs, "\n")
  cat("  Re-randomized datasets:", x$config$handling_rerand, "\n")

  invisible(x)
}
