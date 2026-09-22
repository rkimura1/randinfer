#' @rdname print_methods
#' @exportS3Method
print.rtrisk <- function(x, digits = 3, ...) {
  if (x$estimand == "RD") {
    analysis <- "Modified least-squares regression"
  } else if (x$estimand == "log-RR") {
    analysis <- "Modified Poisson regression"
  } else if (x$estimand == "log-OR") {
    analysis <- "Logistic regression"
  }

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis
  )
}
