#' @rdname print_methods
#' @exportS3Method
print.rtrisk <- function(x, digits = 3, ...) {
  if (x$config$family == "gaussian") {
    analysis <- "Modified least-squares regression"
  } else if (x$config$family == "poisson") {
    analysis <- "Modified Poisson regression"
  } else if (x$config$family == "binomial") {
    analysis <- "Logistic regression"
  }

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis
  )
}
