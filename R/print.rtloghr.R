#' @rdname print_methods
#' @exportS3Method
print.rtloghr <- function(x, digits = 3, pdigits = 3, ...) {
  analysis <- "Cox model"

  print_rt(
    x = x,
    digits = digits,
    pdigits = pdigits,
    analysis = analysis
  )
}
