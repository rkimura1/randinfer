#' Internal function to calculate pvalues.
#' @keywords internal
calcpval <- function(res0, res1, alternative
                     ) {
  z_trt0 <- res0$zscore
  z_trt1 <- sapply(res1, function(x) x$zscore)

  if (alternative == "greater") {
    pval <- mean(z_trt1 - z_trt0 >= 0, na.rm = TRUE)
  }
  if (alternative == "less") {
    pval <- mean(z_trt0 - z_trt1 >= 0, na.rm = TRUE)
  }
  if (alternative == "two_sided") {
    pval <- mean(z_trt1 - abs(z_trt0) >= 0, na.rm = TRUE) +
      mean(-abs(z_trt0) - z_trt1 >= 0, na.rm = TRUE)
  }

  list(
    z_trt1 = z_trt1,
    pval = pval
  )
}
