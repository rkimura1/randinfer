#' Print method to summarize the results from \code{rtrmst}
#'
#' @param x An object of class \code{rtrmst}.
#' @param pdigit A non-negative integer specifying the number of digits after
#'  the decimal point for printing p-values (default is 3).
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rtrmst <- function(x, pdigit = 3, ...) {
  cat("========= Summary =========\n")

  if (x$cov_adj == "str") {
    if (x$w == "n") {
      w_txt <- "stratum sizes"
    } else if (x$w == "invvar") {
      w_txt <- "the inverse of the variances"
    } else if (x$w == "equal") {
      w_txt <- "equal across strata"
    } else if (x$w == "mh") {
      w_txt <- "Mantel-Haenszel"
    }

    cat(
      sprintf(
        "Pooled dRMST (weights: %s): %.3f\n",
        w_txt,
        x$res0$stat
      )
    )

    cat(
      "  Covariates:",
      paste(deparse(x$cform), collapse = " "),
      "\n"
    )

    lines <- vapply(
      seq_along(x$fit_by_stratum$sub_estimate),
      function(i) {
        val <- x$fit_by_stratum$sub_estimate[i]
        val_txt <- if (is.na(val)) "NA" else sprintf("%.3f", val)
        sprintf("  stratum %s: %s", i, val_txt)
      },
      character(1)
    )

    cat(paste(lines, collapse = "\n"), "\n")

    has_na <- any(is.na(x$fit_by_stratum$sub_estimate))
    if (has_na) {
      cat(
        " Note: one arm had no subjects in at least one stratum.\n"
      )
    }
  }

  if (x$cov_adj == "reg") {
    cat(sprintf(
      "Estimated dRMST using IPCW (tau = %.1f): %.3f\n", x$tau,
      x$res0$stat
    ))
    cat(
      "  Covariates:",
      paste(deparse(x$cform), collapse = " "),
      "\n"
    )
  }

  p_txt <- function(p) {
    sprintf(paste0("%.", pdigit, "f"), p)
  }

  if (isTRUE(x$use_z)) {
    pval <- x$rt$zpval
  } else {
    pval <- x$rt$pval
  }

  if (x$margin == 0) {
    if (isTRUE(x$use_z)) {
      scale_label <- "(based on Z-statistic):"
    } else {
      scale_label <- "(based on adjusted dRMST):"
    }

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

  cat(sprintf(
    paste0(
      "Handling rule for non-estimable cases due to censoring:\n",
      "  \"%s\" for the observed dataset\n",
      "  \"%s\" for the re-randomized datasets\n"
    ),
    x$handling_obs, x$handling_rerand
  ))

  invisible(x)
}
