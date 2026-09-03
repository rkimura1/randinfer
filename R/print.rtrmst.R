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
  extra_txt <- paste0(
    sprintf(" Truncation time (tau): %.1f\n", x$config$tau),
    " Handling rule for non-estimable cases:\n",
    "  Observed dataset: ", x$config$handling_obs, "\n",
    "  Re-randomized datasets: ", x$config$handling_rerand, "\n"
  )

  print_rt(
    x = x,
    digits = digits,
    analysis = "IPCW adjustment",
    extra_txt = extra_txt
  )
}
