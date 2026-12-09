#' @keywords internal
print_rt <- function(x, digits = 3, pdigits = 3, analysis, extra_txt = NULL) {
  # p-value and alternative hypothesis
  if (x$config$alternative == "greater") {
    pval <- x$rt$u_pval
    alt_txt <- sprintf(
      "%s > %g",
      x$effect,
      x$config$beta0
    )
  } else if (x$config$alternative == "less") {
    pval <- x$rt$l_pval
    alt_txt <- sprintf(
      "%s < %g",
      x$effect,
      x$config$beta0
    )
  } else if (x$config$alternative == "two_sided") {
    pval <- x$rt$two_pval
    alt_txt <- sprintf(
      "%s \u2260 %g",
      x$effect,
      x$config$beta0
    )
  }

  # test method
  if (x$config$test == "score") {
    stat_txt <- "z.score"
    method_txt <- "Score-based randomization test"
  } else if (x$config$test == "wald") {
    stat_txt <- "z.wald"
    method_txt <- "Wald-based randomization test"
  } else if (x$config$test == "naive") {
    stat_txt <- "estimate - beta0"
    method_txt <- "Naive randomization test"
  }

  if (x$config$test != "naive") {
    if (x$config$se_type == "robust") {
      se_txt <- "robust SE"
    } else if (x$config$se_type == "model") {
      se_txt <- "model-based SE"
    } else if (x$config$se_type == "greenwood") {
      se_txt <- "Greenwood SE"
    }
    method_txt <- sprintf("%s (%s)", method_txt, se_txt)
  }

  # randomization procedure
  if (x$config$rand == "simple") {
    rand_txt <- "Simple 1:1"
  } else if (x$config$rand == "permutation") {
    rand_txt <- "Permutation"
  } else if (x$config$rand == "strblock") {
    rand_txt <- sprintf(
      "Stratified block (block size = %s)",
      paste(x$config$bsize * 2, collapse = ", ")
    )
  } else if (x$config$rand == "trtmat") {
    rand_txt <- "User-supplied (trtmat)"
  } else if (x$config$rand == "minimization") {
    if (is.null(x$config$maxdiff)) {
      rand_txt <- sprintf(
        "Minimization (p = %g)",
        x$config$p
      )
    } else {
      rand_txt <- sprintf(
        "Minimization (p = %g, maxdiff = %g, pmaxdiff = %g)",
        x$config$p,
        x$config$maxdiff,
        x$config$pmaxdiff
      )
    }
  }

  # result table
  est_width <- max(
    nchar("effect"),
    nchar(x$effect)
  ) + 2

  cat(sprintf(
    " %-*s %10s %10s %10s\n",
    est_width,
    "effect",
    "estimate",
    stat_txt,
    "p.value"
  ))

  cat(sprintf(
    " %-*s %10.*f %10.*f %10.*f\n",
    est_width,
    x$effect,
    digits, x$res0$est,
    digits, x$res0$stat,
    pdigits, pval
  ))

  # class-specific information
  if (!is.null(extra_txt)) {
    cat(extra_txt)
  }

  # method
  cat("\n")
  cat("Method:", method_txt, "\n")
  cat(" Alternative hypothesis:", alt_txt, "\n")

  # analysis
  cat(sprintf(" Complete cases: %d", sum(x$ccflag)))
  if (any(!x$ccflag)) {
    cat(sprintf(
      " (%d excluded due to missingness)",
      sum(!x$ccflag)
    ))
  }
  cat("\n")

  cat(" Analysis method:", analysis, "\n")
  if (inherits(x, "rtrmst_str")) {
    cat(
      " Stratification factors:",
      paste(deparse(x$config$sform), collapse = " "),
      "\n"
    )
  } else {
    form <- stats::update(x$config$cform, ~ trt + .)
    cat(
      " Analysis formula:",
      paste(deparse(form), collapse = " "),
      "\n"
    )
  }

  # randomization
  cat(
    " Re-randomizations:",
    format(x$config$m, big.mark = ","),
    "\n"
  )
  cat(" Randomization:", rand_txt, "\n")

  if (x$config$rand %in% c("strblock", "minimization")) {
    cat(
      " Randomization adjustment factors:",
      paste(deparse(x$config$rform), collapse = " "),
      "\n"
    )
  }

  invisible(x)
}
