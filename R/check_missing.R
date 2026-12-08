#' @keywords internal
check_missing <- function(...) {
  values <- list(...)

  for (arg in names(values)) {
    if (anyNA(values[[arg]])) {
      cli::cli_abort("Missing values are not allowed in `{arg}`.")
    }
  }

  invisible(NULL)
}
