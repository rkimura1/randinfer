#' Print method to summarize the results from \code{rerandtest}
#'
#' @param x An object of class \code{rerandtest}.
#' @param pdigit A non-negative integer specifying the number of digits after
#'  the decimal point for printing p-values (default is 3).
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rerandtest <- function(x, pdigit = 3, ...) {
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
        "pooled dRMST (weights: %s): %.3f\n",
        w_txt,
        x$estimate
        )
      )

      lines <- vapply(
        seq_along(x$sub_estimate),
        function(i) {
          val <- x$sub_estimate[i]
          val_txt <- if (is.na(val)) "NA" else sprintf("%.3f", val)
          sprintf(" stratum %s: %s", i, val_txt)
        },
        character(1)
      )

      cat(paste(lines, collapse = "\n"), "\n")

      has_na <- any(is.na(x$sub_estimate))

      if (has_na) {
        cat("Note: excluded from dRMST calculation (NA): one treatment arm had no subjects\n")
      }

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

  p_txt <- function(p) {
    sprintf(paste0("%.", pdigit, "f"), p)
  }

  if (x$margin == 0) {
    if (x$alternative == "greater") {
      cat("p-value for upper (one-sided):", p_txt(x$pval), "\n")
    }
    if (x$alternative == "less") {
      cat("p-value for lower (one-sided):", p_txt(x$pval), "\n")
    }
    if (x$alternative == "two_sided") {
      cat("p-value for two-sided:", p_txt(x$pval), "\n")
    }
    if (x$alternative == "all") {
      cat("p-value for upper (one-sided):", p_txt(x$pval["greater"]), "\n")
      cat("p-value for lower (one-sided):", p_txt(x$pval["less"]), "\n")
      cat("p-value for two-sided:", p_txt(x$pval["two_sided"]), "\n")
    }
  } else {
    cat("p-value for Garthwaite's method:", p_txt(x$pval[1]), "\n")
    cat("p-value for simple method:", p_txt(x$pval[2]), "\n")
  }

  cat("margin:", round(x$margin, 1), "\n")

  if (x$rand == "simple") {
    cat("randomization: simple 1:1", "\n")
  }
  if (x$rand == "strblock") {
    cat(
      "randomization: stratified block with an actual block size of",
      x$bsize * 2, "\n"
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

  if (x$estimand == "str_drmst") {
    cat(sprintf(
      paste0(
        "handling rule for non-estimable cases due to censoring:\n",
        "  %s for the observed dataset\n",
        "  %s for the re-randomized datasets\n"
      ),
      x$handling_obs, x$handling_rerand
    ))
  }

  invisible(x)
}
