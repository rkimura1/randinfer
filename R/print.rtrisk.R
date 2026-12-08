#' @rdname print_methods
#' @exportS3Method
print.rtrisk <- function(x, digits = 3, pdigits = 3, ...) {
  if (x$effect == "RD") {
    analysis <- "Linear regression"
  } else if (x$effect == "log-RR") {
    analysis <- "Poisson regression"
  } else if (x$effect == "log-OR") {
    analysis <- "Logistic regression"
  }

  print_rt(
    x = x,
    digits = digits,
    pdigits = pdigits,
    analysis = analysis
  )
}
