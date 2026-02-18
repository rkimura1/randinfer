#' Print method to summarize the results from \code{rtlogor} or \code{rtrisk}.
#'
#' @param x An object of class \code{rtloghr}.
#' @param pdigit A non-negative integer specifying the number of digits after
#'  the decimal point for printing p-values (default is 3).
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rtcate <- function(x, pdigit = 3, ...) {
  cat("========= Summary =========\n")
  if (x$family == "gaussian"){
    text <- paste0("Estimated RD using the modified ",
                   "least-squares regression: %.3f\n")

    scale_label <- "(based on RD):"

  }
  if (x$family == "poisson"){
    text <- paste0("Estimated log-RR using the modified ",
                   "poisson regression model: %.3f\n")
    scale_label <- "(based on log-RR):"

  }
  if (x$family == "binomial") {
    text <- "Estimated logOR using the logistic regression model: %.3f\n"
    scale_label <- "(based on log-OR):"
  }

  cat(sprintf(text, x$res0$stat))
  cat(
    "  Covariates:",
    paste(deparse(x$cform), collapse = " "),
    "\n"
  )

  p_txt <- function(p) {
    sprintf(paste0("%.", pdigit, "f"), p)
  }

  if (isTRUE(x$use_z)) {
    pval <- x$rt$zpval
    scale_label <- "(based on Z-statistic):"
  } else {
    pval <- x$rt$pval
  }

  if (x$margin == 0) {
    if (x$alternative == "greater") {
      cat(
        "Upper one-sided p-value",
        scale_label,
        p_txt(pval)
      )
    } else if (x$alternative == "less") {
      cat(
        "Lower one-sided p-value",
        scale_label,
        p_txt(pval)
      )
    } else if (x$alternative == "two_sided") {
      cat(
        "Two-sided p-value",
        scale_label,
        p_txt(pval)
      )
    }
    cat("\n")
  } else {
    cat("p-value for Garthwaite's method:", p_txt(pval[1]), "\n")
    cat("p-value for simple method:", p_txt(pval[2]), "\n")
  }
  cat("  Re-randomizations:", x$m, "\n")
  cat("  Margin:", round(x$margin, 1), "\n")

  cat("Randomization:", "\n")
  if (x$rand == "simple") {
    cat("  Simple 1:1", "\n")
  }
  if (x$rand == "strblock") {
    cat(
      "  Stratified block with an actual block size of",
      x$bsize * 2, "\n"
    )
  }
  if (x$rand == "minimization") {
    cat(
      sprintf("  Minimization with p = %.3f", x$p),
      "\n"
    )
  }
  cat(
    "  Stratification factors:",
    paste(deparse(x$rform), collapse = " "),
    "\n"
  )

  invisible(x)
}
