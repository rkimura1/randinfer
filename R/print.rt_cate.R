#' Print method to summarize the results from \code{rt_cate}
#'
#' @param x An object of class \code{rt_cate}.
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rt_cate <- function(x, ...) {
  cat("========= Summary =========\n")

  if (x$use_z == TRUE) {
    cat("Z statistics for ")
  }
  if (x$family == "gaussian") {
    cat(sprintf("adjusted risk diff using modified OLS: %.3f\n", x$estimate))
  }
  if (x$family == "poisson") {
    cat(sprintf(
      "adjusted risk ratio using modified poisson regresion: %.3f\n",
      x$estimate
    ))
  }
  if (x$family == "binomial") {
    cat(sprintf(
      "adjusted odds ratio using logistic regression: %.3f\n",
      x$estimate
    ))
  }

  if (x$margin == 0) {
    if (x$alternative == "greater") {
      cat(sprintf("p-value for upper (one-sided): %.3f\n", x$pval))
    }
    if (x$alternative == "less") {
      cat(sprintf("p-value for lower (one-sided): %.3f\n", x$pval))
    }
    if (x$alternative == "two.sided") {
      cat(sprintf("p-value for two-sided: %.3f\n", x$pval))
    }
    if (x$alternative == "all") {
      cat(sprintf("p-value for upper (one-sided): %.3f\n", x$pval["greater"]))
      cat(sprintf("p-value for lower (one-sided): %.3f\n", x$pval["less"]))
      cat(sprintf("p-value for two-sided: %.3f\n", x$pval["two.sided"]))
    }
  } else {
    cat("p-value for Garthwaite's method:", round(x$pval[1], 3), "\n")
    cat("p-value for simple method:", round(x$pval[2], 3), "\n")
  }
  cat("margin:", round(x$margin, 1), "\n")
  cat("re-randomizations:", x$m, "\n")
  cat("Notes:\n")
  if (x$use_z == TRUE) {
    cat(
      "* The pvalue was calculated based on randomization test using",
      "Z statistics.\n"
    )
  } else {
    cat("* The pvalue was calculated based on randomization test\n")
    cat("  using Estimates itself or log-rank score.\n")
  }

  invisible(x)
}
