#' Internal function to calculate pvalues.
#' @keywords internal
calcpval <- function(use_z, res0, res1, margin, alternative,
                     chg_ratio) {
  if (isTRUE(use_z)) {
    stat_trt0 <- res0$z
    stat_trt1 <- sapply(res1, function(x) x$z)
    se_trt1 <- sapply(res1, function(x) x$se) # for margin
    stat_trt1_shift1 <- stat_trt1 - chg_ratio * margin / se_trt1
    stat_trt1_shift2 <- stat_trt1 - margin / se_trt1
  } else {
    stat_trt0 <- res0$stat
    stat_trt1 <- sapply(res1, function(x) x$stat)
    stat_trt1_shift1 <- stat_trt1 - chg_ratio * margin
    stat_trt1_shift2 <- stat_trt1 - margin
  }

  if (margin != 0) {
    p_gre1 <- mean(stat_trt1_shift1 - stat_trt0 >= 0, na.rm = TRUE)
    p_gre2 <- mean(stat_trt1_shift2 - stat_trt0 >= 0, na.rm = TRUE)
    pval <- c(p_gre1, p_gre2)
  } else {
    p_gre <- mean(stat_trt1 - stat_trt0 >= 0, na.rm = TRUE)
    p_les <- mean(stat_trt0 - stat_trt1 >= 0, na.rm = TRUE)
    p_two <- mean(stat_trt1 - abs(stat_trt0) >= 0, na.rm = TRUE) +
      mean(-abs(stat_trt0) - stat_trt1 >= 0, na.rm = TRUE)

    if (alternative == "greater") {
      pval <- p_gre
    }
    if (alternative == "less") {
      pval <- p_les
    }
    if (alternative == "two.sided") {
      pval <- p_two
    }
    if (alternative == "all") {
      pval <- c(greater = p_gre, less = p_les, two_sided = p_two)
    }
  }

  list(
    stat_trt1 = stat_trt1,
    stat_trt1_shift1 = stat_trt1_shift1,
    stat_trt1_shift2 = stat_trt1_shift2,
    pval = pval
  )
}
