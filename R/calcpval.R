#' Internal function to calculate pvalues.
#' @keywords internal
calcpval <- function(stat_obs, stat_rdist) {
  u_pval <- mean(stat_rdist -  stat_obs >= 0, na.rm = TRUE)
  l_pval <- mean(stat_obs - stat_rdist >= 0, na.rm = TRUE)
  two_pval <- min(1, 2 * min(u_pval, l_pval))
  list(
    stat_rdist = stat_rdist,
    u_pval = u_pval,
    l_pval = l_pval,
    two_pval = two_pval
  )
}
