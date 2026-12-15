#' @keywords internal
calcpval <- function(stat_obs, stat_rdist, test, effect, tau = NULL) {
  invalid <- sum(is.na(stat_rdist))

  if (invalid > 0) {
    cli::cli_abort(
      paste0(
        "{invalid} of {length(stat_rdist)} statistics are NA or NaN in ",
        "the randomization distribution."
      )
    )
  }

  eps <- .Machine$double.eps
  if (test == "naive") {
    scale <- if (effect %in% c("dRMST", "pooled_dRMST")) tau else 1
    s <- stats::sd(stat_rdist[is.finite(stat_rdist)])
    if (!is.finite(s)) s <- 0
    tol <- max(sqrt(eps) * s, 64 * eps * scale)
  } else {
    tol <- sqrt(eps)
  }

  u_pval <- mean(stat_rdist >= stat_obs - tol)
  l_pval <- mean(stat_rdist <= stat_obs + tol)
  two_pval <- min(1, 2 * min(u_pval, l_pval))

  list(
    stat_rdist = stat_rdist,
    u_pval = u_pval,
    l_pval = l_pval,
    two_pval = two_pval
  )
}
