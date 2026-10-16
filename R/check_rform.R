#' @keywords internal
check_rform <- function(rform, rand) {
  if (is.null(rform)) {
    if (rand %in% c("strblock", "minimization")) {
      cli::cli_abort(
        "`rform` must be specified for `rand = '{rand}'`."
      )
    }
    rform <- ~ 1
  }

  rterms <- stats::terms(rform)

  if (any(attr(rterms, "order") > 1)) {
    cli::cli_abort(
      "Interaction terms are not supported in `rform`."
    )
  }

  if (rand == "minimization" &&
      length(attr(rterms, "term.labels")) == 0) {
    cli::cli_abort(
      "At least one randomization factor is required for `rand = '{rand}'`."
    )
  }

  rform
}
