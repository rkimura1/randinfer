#' Internal function to calculate pvalues.
#' @keywords internal
calcpval <- function(trt1, trt0, res0, res1, margin, alternative,
                     shift_adj = TRUE,
                     use_se_trt0 = TRUE
                     ) {
  n <- length(trt0)
  switch_ratio <- apply(
    trt1,
    2,
    function(x) {
      sumx <- sum(x)
      sum(x - trt0 == 1) / sumx + sum(x - trt0 == -1) / (n - sumx)
    }
  )

  if (isTRUE(shift_adj)){
    shift_ratio <- switch_ratio
  } else {
    shift_ratio <- 1
  }

  z_trt0 <- res0$z
  z_trt1 <- sapply(res1, function(x) x$z)
  se_trt0 <- res0$se
  se_trt1 <- sapply(res1, function(x) x$se)
  est_trt0 <- res0$stat
  est_trt1 <- sapply(res1, function(x) x$stat)
  est_trt1_shift <- est_trt1 - shift_ratio * margin

  if (isTRUE(use_se_trt0)){
    z_trt1_shift <- z_trt1 - shift_ratio * margin / se_trt0
  } else {
    z_trt1_shift <- z_trt1 - shift_ratio * margin / se_trt1
  }

  if (margin != 0) {
    # upper one-sided
    pval <- mean(est_trt1_shift - est_trt0 >= 0, na.rm = TRUE)
    zpval <- mean(z_trt1_shift - z_trt0 >= 0, na.rm = TRUE)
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
    est_trt1_shift = est_trt1_shift,
    se_trt1 = se_trt1,
    z_trt1 = z_trt1,
    z_trt1_shift = z_trt1_shift,
    switch_ratio = switch_ratio,
    pval = pval,
    zpval = zpval
  )
}
