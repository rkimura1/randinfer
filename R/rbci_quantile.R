#' @keywords internal
rbci_quantile <- function(x, conf_level) {
  if (x$config$test != "wald") {
    cli::cli_abort(
      "`tech = \"quantile\"` is available only when `test = \"wald\"`."
    )
  }

  q <- unname(
    stats::quantile(
      abs(x$rt$stat_rdist),
      probs = conf_level,
      na.rm = TRUE
    )
  )

  if (identical(x$config$method, "km")) {
    se <- x$res0$se_greenwood
  } else {
    se <- x$res0$se_robust
  }

  ci <- c(
    lower = x$res0$est - q * se,
    upper = x$res0$est + q * se
  )

  list(
    ci = ci,
    quantile = q
  )
}
