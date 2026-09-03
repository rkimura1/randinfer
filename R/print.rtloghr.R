#' @rdname print_methods
#' @exportS3Method
print.rtloghr <- function(x, digits = 3, ...) {
  if (x$config$strat) {
    analysis <- "Stratified Cox model"
  } else {
    analysis <- "Cox model"
  }

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis
  )
}
