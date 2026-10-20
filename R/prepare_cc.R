#' @keywords internal
prepare_cc <- function(input, formula) {
  fields <- setdiff(names(input), "covdf")
  covariates <- input$covdf[, all.vars(formula), drop = FALSE]
  ccflag <- stats::complete.cases(c(input[fields], as.list(covariates)))

  if (!any(ccflag)) {
    cli::cli_abort("No complete cases are available for analysis.")
  }

  if (!all(c(0, 1) %in% input$trt[ccflag])) {
    cli::cli_abort("Both treatment arms must contain complete cases.")
  }

  if (any(!ccflag)) {
    input[fields] <- lapply(input[fields], function(x) x[ccflag])
    input$covdf <- droplevels(input$covdf[ccflag, , drop = FALSE])
  }

  list(ccdata = input, ccflag = ccflag)
}
