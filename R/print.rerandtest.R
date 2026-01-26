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
      cat(sprintf("stratified dRMST (tau = %.1f): %.3f\n", x$tau, x$estimate))
      cat(sprintf("dRMSTs for each stratum (tau = %.1f):\n", x$tau))

      strata_ids <- seq_along(x$sub_estimate)

      handling_obs_raw <- x$handling_obs
      handled_flag <- rep(FALSE, length(strata_ids))
      handled_methods <- character(0)

      if (!is.null(handling_obs_raw)) {
        ho <- as.character(handling_obs_raw)

        if (length(ho) == 1L) {
          if (!is.na(ho) && nzchar(trimws(ho))) {
            handled_flag[] <- TRUE
            handled_methods <- ho
          }
        } else {
          if (length(ho) == length(strata_ids)) {
            handled_flag <- !is.na(ho) & nzchar(trimws(ho))
            handled_methods <- unique(trimws(ho[handled_flag]))
          } else if (!is.na(ho[1]) && nzchar(trimws(ho[1]))) {
            handled_flag[] <- TRUE
            handled_methods <- unique(trimws(ho))
          }
        }
      }

      has_na <- any(is.na(x$sub_estimate))
      has_handled <- any(handled_flag)

      lines <- vapply(
        strata_ids,
        function(i) {
          val <- x$sub_estimate[i]
          star <- if (is.na(val)) "*" else ""
          dagger <- if (handled_flag[i]) "\u2020" else ""

          val_txt <- if (is.na(val)) "NA" else sprintf("%.3f", val)
          sprintf(" stratum %s: %s%s%s", i, val_txt, star, dagger)
        },
        character(1)
      )

      cat(paste(lines, collapse = "\n"), "\n")

      if (has_na) {
        cat("* excluded from dRMST calculation: one treatment arm had no subjects\n")
      }
      if (has_handled) {
        hm <- paste(handled_methods, collapse = ", ")
        cat(sprintf("\u2020 estimated using %s\n", hm))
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

  cat("Notes:\n")
  if (x$use_z == TRUE) {
    cat(
      "* The p-value was calculated based on randomization test",
      "using Z statistics.\n",
      sep = " "
    )
  } else {
    cat("- The pvalue was calculated based on randomization test\n")
    cat("  using Estimates itself or log-rank score.\n")
  }

  if (x$estimand == "str_drmst") {
    cat(
      paste0(
        "- The stratified dRMST was a weighted average of ",
        "stratum-specific dRMSTs.\n"
      )
    )
    if (x$w == "n") {
      cat("- Weights: stratum sizes.\n")
    }
    if (x$w == "invvar") {
      cat("- Weights: inverse of the variances of dRMSTs.\n")
    }
    if (x$w == "equal") {
      cat("- Weights: equal (sum to 1).\n")
    }
    if (x$w == "mh") {
      cat("- Weights: Mantel–Haenszel.\n")
    }

    tab <- table(x$strata)

    vals <- 0:3

    prop_mat <- vapply(
      vals,
      function(v) rowMeans(x$case_trt1 == v),
      numeric(length(tab))
    )
    rownames(prop_mat) <- names(tab)
    colnames(prop_mat) <- as.character(vals)

    digits <- 1

    handled_cases  <- c("1")
    excluded_cases <- c("3")

    handling_method <- paste(as.character(x$handling_rerand), collapse = ", ")

    print_case_block <- function(case, heading) {
      if (!(case %in% colnames(prop_mat))) return(invisible(NULL))

      p <- prop_mat[, case]
      nz <- which(p != 0)
      if (length(nz) == 0) return(invisible(NULL))

      lines <- sprintf(
        "stratum %s: %.*f%%",
        rownames(prop_mat)[nz],
        digits,
        100 * p[nz]
      )

      cli::cli_text(paste0("- ", heading))
      cli::cli_ul(lines)

      invisible(NULL)
    }

    for (case in excluded_cases) {
      heading_excl <-
        paste0(
          "Proportion of re-randomized datasets excluded from dRMST",
          "calculation because one arm had no subjects within each stratum:"
        )

      print_case_block(case, heading_excl)
    }

    if (length(handled_cases) > 0) {
      p_hand <- rowMeans(prop_mat[, handled_cases, drop = FALSE])
      nz <- which(p_hand != 0)
      if (length(nz) > 0) {
        lines <- sprintf(
          "stratum %s: %.*f%%",
          rownames(prop_mat)[nz],
          digits,
          100 * p_hand[nz]
        )
        heading_hand <- sprintf(
          "Proportion of re-randomized datasets handled by %s for dRMST
          calculation, within each stratum:",
          handling_method
        )
        cli::cli_text(paste0("- ", heading_hand))
        cli::cli_ul(lines)
      }
    }

  }

  invisible(x)
}
