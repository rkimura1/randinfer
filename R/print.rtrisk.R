#' @rdname print_methods
#' @exportS3Method
print.rtrisk <- function(x, digits = 3, ...) {
  if (x$effect == "RD") {
    analysis <- "Modified least-squares regression"
  } else if (x$effect == "log-RR") {
    analysis <- "Modified Poisson regression"
  } else if (x$effect == "log-OR") {
    analysis <- "Logistic regression"
  }

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis
  )
}
