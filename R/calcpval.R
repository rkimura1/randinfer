#' Internal function to calculate pvalues.
#' @keywords internal
calcpval <- function(trt1, trt0, res0, res1, margin, alternative
                     ) {
  n <- length(trt0)
  chg_ratio <- apply(
    trt1,
    2,
    function(x) {
      sumx <- sum(x)
      sum(x - trt0 == 1) / sumx + sum(x - trt0 == -1) / (n - sumx)
    }
  )

  z_trt0 <- res0$z
  z_trt1 <- sapply(res1, function(x) x$z)
  se_trt1 <- sapply(res1, function(x) x$se)
  z_trt1_shift1 <- z_trt1 - chg_ratio * margin / se_trt1
  z_trt1_shift2 <- z_trt1 - margin / se_trt1

  est_trt0 <- res0$stat
  est_trt1 <- sapply(res1, function(x) x$stat)
  est_trt1_shift1 <- est_trt1 - chg_ratio * margin
  est_trt1_shift2 <- est_trt1 - margin

  if (margin != 0) {
    p_gre1 <- mean(est_trt1_shift1 - est_trt0 >= 0, na.rm = TRUE)
    p_gre2 <- mean(est_trt1_shift2 - est_trt0 >= 0, na.rm = TRUE)
    zp_gre1 <- mean(z_trt1_shift1 - z_trt0 >= 0, na.rm = TRUE)
    zp_gre2 <- mean(z_trt1_shift2 - z_trt0 >= 0, na.rm = TRUE)

    pval <- c(p_gre1, p_gre2)
    zpval <- c(zp_gre1, zp_gre2)
  } else {
    p_gre <- mean(est_trt1 - est_trt0 >= 0, na.rm = TRUE)
    p_les <- mean(est_trt0 - est_trt1 >= 0, na.rm = TRUE)
    p_two <- mean(est_trt1 - abs(est_trt0) >= 0, na.rm = TRUE) +
      mean(-abs(est_trt0) - est_trt1 >= 0, na.rm = TRUE)

    zp_gre <- mean(z_trt1 - z_trt0 >= 0, na.rm = TRUE)
    zp_les <- mean(z_trt0 - z_trt1 >= 0, na.rm = TRUE)
    zp_two <- mean(z_trt1 - abs(z_trt0) >= 0, na.rm = TRUE) +
      mean(-abs(z_trt0) - z_trt1 >= 0, na.rm = TRUE)

    if (alternative == "greater") {
      pval <- p_gre
      zpval <- zp_gre
    }
    if (alternative == "less") {
      pval <- p_les
      zpval <- zp_les
    }
    if (alternative == "two_sided") {
      pval <- p_two
      zpval <- zp_two
    }
  }

  list(
    trt1 = trt1,
    est_trt1 = est_trt1,
    est_trt1_shift1 = est_trt1_shift1,
    est_trt1_shift2 = est_trt1_shift2,
    se_trt1 = se_trt1,
    z_trt1 = z_trt1,
    z_trt1_shift1 = z_trt1_shift1,
    z_trt1_shift2 = z_trt1_shift2,
    chg_ratio = chg_ratio,
    pval = pval,
    zpval = zpval
  )
}
