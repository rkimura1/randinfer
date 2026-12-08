#' @keywords internal
check_tail_args <- function(tail, arg) {
  rules <- c("none", "extend_to_tau", "switch_to_event")

  if (is.null(names(tail))) {
    if (identical(tail, rules)) {
      tail <- rules[1]
    }
    tail <- c(case1 = tail, case2 = tail)
  }

  if (!identical(sort(names(tail)), c("case1", "case2"))) {
    cli::cli_abort("`{arg}` must have names `case1` and `case2`.")
  }

  if (!all(tail %in% rules)) {
    cli::cli_abort(paste(
      '`{arg}` must be one of `"none"`, `"extend_to_tau"`,',
      'or `"switch_to_event"`.'
    ))
  }

  tail
}
