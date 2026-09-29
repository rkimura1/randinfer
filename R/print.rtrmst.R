#' Print methods for rerand objects
#'
#' Print methods for objects returned by functions in the \code{rerand}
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

  ## censoring handling
  cat(" Handling rule for non-estimable cases:\n")
  cat("  Observed dataset:", x$config$handling_obs, "\n")
  cat("  Re-randomized datasets:", x$config$handling_rerand, "\n")

  invisible(x)
}
