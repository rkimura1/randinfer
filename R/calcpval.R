#' Internal function to calculate p-values.
#' @keywords internal
calcpval <- function(stat_obs, stat_rdist) {
  invalid <- sum(is.na(stat_rdist))

  if (invalid > 0) {
    cli::cli_abort(
      paste0(
        "{invalid} of {length(stat_rdist)} statistics are NA or NaN in ",
        "the randomization distribution."
      )
    )
  }

  u_pval <- mean(stat_rdist -  stat_obs >= 0)
  l_pval <- mean(stat_obs - stat_rdist >= 0)
  two_pval <- min(1, 2 * min(u_pval, l_pval))

  list(
    stat_rdist = stat_rdist,
    u_pval = u_pval,
    l_pval = l_pval,
    two_pval = two_pval
  )
}
