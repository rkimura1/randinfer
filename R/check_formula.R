#' @keywords internal
check_formula <- function(rform, cform = NULL, sform = NULL,
                          covdf, rand, trtmat) {
  if (!is.null(sform)) {
    sterms <- stats::terms(sform)

    if (any(attr(sterms, "order") > 1)) {
      cli::cli_abort(
        "Interaction terms are not supported in `sform`."
      )
    }

    if (length(attr(sterms, "term.labels")) == 0) {
      cli::cli_abort(
        "At least one stratification factor must be specified in `sform`."
      )
    }
  }

  if (!is.null(trtmat)) {
    return(NULL)
  }

  if (!is.null(cform) && rand %in% c("strblock", "minimization")) {
    cterms <- attr(stats::terms(cform), "term.labels")
    vars <- intersect(all.vars(rform), cterms)

    vars <- vars[vapply(vars, function(v) {
      x <- covdf[[v]]
      is.numeric(x) && length(unique(x[!is.na(x)])) > 2
    }, logical(1))]

    if (length(vars) > 0) {
      cli::cli_warn(c(
        paste(
          "Treated as categorical in `rform` but as continuous in `cform`:",
          "{.var {vars}}."
        ),
        "i" = "Convert to factors in `covdf` to treat as categorical in both."
      ))
    }
  }

  if (is.null(rform)) {
    if (rand %in% c("strblock", "minimization")) {
      cli::cli_abort(
        '`rform` must be specified for `rand = "{rand}"`.'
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
    cli::cli_abort(paste(
      "At least one randomization adjustment factor is required for",
      '`rand = "{rand}"`.'
    ))
  }

  rform
}
