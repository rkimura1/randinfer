#' Print method to summarize the output
#'
#' @param x An object of class 'rbci'.
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rbci <- function(x, ...) {
  level <- 100 * (1 - x$alpha)
  lconf <- x$lconf_log
  uconf <- x$uconf_log
  cat(sprintf(
    "%.0f%% Confidence interval: (%.3f, %.3f)\n",
    level, x$lower, x$upper
  ))
  cat("Notes:\n")
  cat(sprintf("* Bisection Iterations: lower=%d, upper=%d\n", x$iter2, x$iter1))
  cat(sprintf("* Re-randomizations: %d\n", x$m))

  if (isTRUE(x$print_log)) {
    cat("\nBisection iteration for lower confidence limit:\n")
    for (i in seq_along(lconf)) {
      cat(sprintf(
        "iter: %d | l=%.3f (p=%.3f), u=%.3f (p=%.3f), mid=%.3f (p=%.3f)\n",
        i,
        lconf[[i]][["l"]], lconf[[i]][["l_pval"]],
        lconf[[i]][["u"]], lconf[[i]][["u_pval"]],
        lconf[[i]][["mid"]], lconf[[i]][["mid_pval"]]
      ))
    }

    cat("\nBisection iteration for upper confidence limit:\n")
    for (i in seq_along(uconf)) {
      cat(sprintf(
        "iter: %d | l=%.3f (p=%.3f), u=%.3f (p=%.3f), mid=%.3f (p=%.3f)\n",
        i,
        uconf[[i]][["l"]], uconf[[i]][["l_pval"]],
        uconf[[i]][["u"]], uconf[[i]][["u_pval"]],
        uconf[[i]][["mid"]], uconf[[i]][["mid_pval"]]
      ))
    }
  }
  invisible(x)
}
