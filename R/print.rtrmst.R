#' Print methods for randinfer objects
#'
#' Print methods for objects returned by functions in the \code{randinfer}
#' package.
#'
#' @param x An object returned by \code{rtloghr}, \code{rtrmst},
#'   \code{rtrmst_str}, \code{rtrisk}, or \code{rbci}.
#' @param digits Number of digits after the decimal point for printing
#'   p-values.
#' @param ... Additional arguments, currently unused.
#'
#' @rdname print_methods
#' @exportS3Method
print.rtrmst <- function(x, digits = 3, ...) {
  analysis_txt <- paste0(
    "IPCW adjustment\n",
    sprintf(" Truncation time (tau): %.1f", x$config$tau)
  )

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis_txt
  )

  # tail handling
  cat(" RMST tail handling for each arm:\n")
  if (x$config$tail_obs["case1"] == x$config$tail_obs["case2"]) {
    cat("  Observed dataset:", x$config$tail_obs["case1"], "\n")
  } else {
    cat("  Observed dataset:\n")
    cat("   Largest observed time censored before tau:",
        x$config$tail_obs["case1"], "\n")
    cat("   All observations censored before tau:",
        x$config$tail_obs["case2"], "\n")
  }

  if (x$config$tail_rerand["case1"] == x$config$tail_rerand["case2"]) {
    cat("  Randomization distribution:", x$config$tail_rerand["case1"], "\n")
  } else {
    cat("  Randomization distribution:\n")
    cat("   Largest observed time censored before tau:",
        x$config$tail_rerand["case1"], "\n")
    cat("   All observations censored before tau:",
        x$config$tail_rerand["case2"], "\n")
  }

  # RMST support note
  case <- x$rmst_case

  if (any(case %in% 1:3)) {
    cat("\n Note:\n")
    if (all(case == 3)) {
      cat(
        "  The largest observed time in both arms is an event",
        "and is smaller than `tau`.\n"
      )
    } else if (all(case == 1)) {
      cat(
        "  The largest observed time in both arms is censored",
        "and is smaller than `tau`.\n"
      )
    } else if (all(case == 2)) {
      cat(
        "  All observations in both arms are censored before `tau`.\n"
      )
    } else {
      if (case[1] == 3) {
        cat(
          "  The largest observed time in arm=0 is an event",
          "and is smaller than `tau`.\n"
        )
      } else if (case[1] == 1) {
        cat(
          "  The largest observed time in arm=0 is censored",
          "and is smaller than `tau`.\n"
        )
      } else if (case[1] == 2) {
        cat(
          "  All observations in arm=0 are censored before `tau`.\n"
        )
      }

      if (case[2] == 3) {
        cat(
          "  The largest observed time in arm=1 is an event",
          "and is smaller than `tau`.\n"
        )
      } else if (case[2] == 1) {
        cat(
          "  The largest observed time in arm=1 is censored",
          "and is smaller than `tau`.\n"
        )
      } else if (case[2] == 2) {
        cat(
          "  All observations in arm=1 are censored before `tau`.\n"
        )
      }
    }
  }
  invisible(x)
}
