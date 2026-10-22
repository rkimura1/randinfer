#' @rdname print_methods
#' @exportS3Method
print.rtloghr <- function(x, digits = 3, ...) {
  analysis <- "Cox model"

  print_rt(
    x = x,
    digits = digits,
    analysis = analysis
  )
}
