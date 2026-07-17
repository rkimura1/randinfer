# score-based strrbci-simのやつと同値
rbci3_sim <- function(trt0, event, time, cform, covdf,
                  res0, rt, truebeta,
                  alpha = 0.05, l_init, u_init, maxiter = 20,
                  print_log = FALSE) {
  hatbeta <- res0$stat
  sobs <- 0
  m <- length(rt$est_trt1)

  ccov <- as.matrix(covdf[, all.vars(cform), drop = FALSE])
  storage.mode(ccov) <- "double"
  data <- data.frame(time, event, ccov)

  form1full <- as.formula(
    bquote(Surv(time, event) ~ trt1 + .(cform[[2]]))
  )

  ysurv <- Surv(time, event)
  ctrl <- coxph.control(timefix = FALSE)
  init0 <- rep(0, ncol(ccov))
  w1 <- rep(1, length(time))

  mid_rdist <- rep(NA, m)
  lower <- NA_real_
  upper <- NA_real_
  iter1 <- 0
  iter2 <- 0

  # Upper limit of rbci
  if (hatbeta < truebeta) {
    l <- l_init
    u <- u_init
    while (abs(u - l) >= 0.001) {
      mid <- (l + u) / 2 - hatbeta
      iter1 <- iter1 + 1
      mid_rdist <- rep(NA, m)

      for (k in 1:m) {
        trt1 <- rt$trt1[,k]
        off <- mid * trt1
        data$trt1 <- trt1

        fit1 <- coxph.fit(
          x = ccov,
          y = ysurv,
          strata = NULL,
          offset = off,
          init = init0,
          control = ctrl,
          weights = w1,
          method = "efron",
          rownames = NULL,
          resid = FALSE
        )

        fits1 <- coxph(
          form1full,
          data = data,
          init = c(trt1 = mid, fit1$coefficients),
          iter.max = 0
        )

        v1 <- fits1$var[1, 1]
        score1 <- colSums(residuals(fits1, type = "score"))

        mid_rdist[k] <- -score1["trt1"] * sqrt(v1)
      }

      mid_pval <- sum((sobs - mid_rdist) >= 0) / m

      if (mid_pval < alpha / 2) {
        u <- (l + u) / 2
      } else {
        l <- (l + u) / 2
      }

      if (iter1 == maxiter) {
        break
      }
    }

    upper <- u
  }

  # Lower limit of rbci
  if (truebeta < hatbeta) {
    l <- l_init
    u <- u_init
    while (abs(u - l) >= 0.001) {
      mid <- (l + u) / 2 - hatbeta
      iter2 <- iter2 + 1
      mid_rdist <- rep(NA, m)

      for (k in 1:m) {
        trt1 <- rt$trt1[,k]
        off <- mid * trt1
        data$trt1 <- trt1

        fit1 <- coxph.fit(
          x = ccov,
          y = ysurv,
          strata = NULL,
          offset = off,
          init = init0,
          control = ctrl,
          weights = w1,
          method = "efron",
          rownames = NULL,
          resid = FALSE
        )

        fits1 <- coxph(
          form1full,
          data = data,
          init = c(trt1 = mid, fit1$coefficients),
          iter.max = 0
        )

        v1 <- fits1$var[1, 1]
        score1 <- colSums(residuals(fits1, type = "score"))
        mid_rdist[k] <- -score1["trt1"] * sqrt(v1)
      }

      mid_pval <- sum((mid_rdist - sobs) >= 0) / m

      if (mid_pval > alpha / 2) {
        u <- (l + u) / 2
      } else {
        l <- (l + u) / 2
      }

      if (iter2 == maxiter) {
        break
      }
    }

    lower <- l
  }

  if (truebeta == hatbeta) {
    lower <- hatbeta
    upper <- hatbeta
  }

  out <- list()
  out$alpha <- alpha
  out$m <- m
  out$estimate <- hatbeta
  out$lower <- lower
  out$upper <- upper
  out$iter1 <- iter1
  out$iter2 <- iter2

  out$trueside <- if (hatbeta < truebeta) {
    "upper"
  } else if (hatbeta > truebeta) {
    "lower"
  } else {
    "equal"
  }
  out
}
