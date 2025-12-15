#' Print method to summarize the results from \code{rerandtest}
#'
#' @param x An object of class \code{rerandtest}.
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rerandtest <- function(x, ...) {
  cat("========= Summary =========\n")

  if (x$estimand == "str_maxcombo") {
    cat(
      "maximum of Z statistics for stratified maxcombo test:",
      round(x$estimate, 3), "\n"
    )
    # cat("FH class of G(rho, gamma)")
    cat("rho:", x$rho, ",", "gamma", x$gamma, "\n")
  } else {
    if (x$zstat == TRUE) {
      cat("Z statistics for ")
    }
    if (x$estimand == "str_drmst") {
      cat(sprintf("stratified dRMST (tau = %.1f): %.3f\n", x$tau, x$estimate))
    }
    if (x$estimand == "adj_drmst") {
      cat(sprintf(
        "adjusted dRMST using IPCW (tau = %.1f): %.3f\n", x$tau,
        x$estimate
      ))
    }
    if (x$estimand == "str_logrank") {
      cat(sprintf("stratified log-rank score: %.3f\n", x$estimate))
    }
    if (x$estimand == "adj_loghr") {
      cat(sprintf("adjusted log-HR: %.3f\n", x$estimate))
    }
    if (x$estimand == "str_loghr") {
      cat(sprintf("stratified log-HR: %.3f\n", x$estimate))
    }
  }

  if (x$margin == 0) {
    if (x$alternative == "greater") {
      cat(sprintf("p-value for upper (one-sided): %.3f\n", x$pval))
    }
    if (x$alternative == "less") {
      cat(sprintf("p-value for lower (one-sided): %.3f\n", x$pval))
    }
    if (x$alternative == "two_sided") {
      cat(sprintf("p-value for two-sided: %.3f\n", x$pval))
    }
    if (x$alternative == "all") {
      cat(sprintf("p-value for upper (one-sided): %.3f\n", x$pval["greater"]))
      cat(sprintf("p-value for lower (one-sided): %.3f\n", x$pval["less"]))
      cat(sprintf("p-value for two-sided: %.3f\n", x$pval["two_sided"]))
    }
  } else {
    cat("p-value for Garthwaite's method:", round(x$pval[1], 3), "\n")
    cat("p-value for simple method:", round(x$pval[2], 3), "\n")
  }
  cat("margin:", round(x$margin, 1), "\n")

  if (x$rand == "simple") {
    cat("randomization: simple 1:1", "\n")
  }
  if (x$rand == "strblock") {
    cat(
      "randomization: stratified block with an actual block size of", x$bsize * 2, "\n"
    )
  }
  if (x$rand == "minimization") {
    cat(
      sprintf("randomization: minimization with p = %.3f", x$p),
      "\n"
    )
  }
  cat(
    "stratification factors used in randomization:",
    paste(deparse(x$rform), collapse = " "),
    "\n"
  )
  cat(
    "covariates adjusted in the analysis:",
    paste(deparse(x$cform), collapse = " "),
    "\n"
  )
  cat("re-randomizations:", x$m, "\n")

  cat("Notes:\n")
  if (x$use_z == TRUE) {
    cat(
      "* The p-value was calculated based on randomization test",
      "using Z statistics.\n",
      sep = " "
    )
  } else {
    cat("* The pvalue was calculated based on randomization test\n")
    cat("  using Estimates itself or log-rank score.\n")
  }

  if (x$estimand == "str_drmst") {
    if (x$w == "n") {
      cat("Stratification was based on standardization.\n")
    }
    if (x$w == "invvar") {
      cat("Stratification was based on the inverse of variance.\n")
    }
    if (x$w == "equal") {
      cat("Stratification was based on the equal weight.\n")
    }
  }

  invisible(x)
}
