#' Internal function to initial check arguments
#' @keywords internal
check_args <- function(
  rform,
  cform,
  margin
) {
  if (is.null(cform)) {
    cform <- rform
  }

  if (length(margin) != 1 || margin < 0) {
    cli::cli_abort("`margin` must be a single numeric value >= 0.")
  }

  list(
    cform = cform,
    margin = margin
  )
}
