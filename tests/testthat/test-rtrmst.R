d <- surv_data()
covdf <- d[, c("c1", "c2", "c3")]

test_that("rtrmst() runs with each effect and test statistic", {
  for (effect in c("dRMST", "log-rRMST")) {
    for (test in c("score", "wald", "naive")) {
      set.seed(1)
      fit <- rtrmst(
        time = d$time, event = d$event, trt = d$trt, covdf = covdf,
        tau = 24, effect = effect, cform = ~ c1 + c2 + c3,
        m = 20, test = test
      )
      expect_rt_result(fit, "rtrmst")
    }
  }
})

test_that("rtrmst() agrees with survRM2::rmst2()", {
  skip_if_not_installed("survRM2")
  ref <- survRM2::rmst2(
    d$time, d$event, d$trt, tau = 24, covariates = as.matrix(covdf)
  )
  tabs <- list(
    "dRMST" = ref$RMST.difference.adjusted,
    "log-rRMST" = ref$RMST.ratio.adjusted
  )
  for (effect in names(tabs)) {
    set.seed(1)
    fit <- rtrmst(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 24, effect = effect, cform = ~ c1 + c2 + c3,
      m = 20, test = "wald"
    )
    expect_equal(fit$res0$est, tabs[[effect]]["arm", "coef"],
                 tolerance = 1e-10)
    expect_equal(fit$res0$se_robust, tabs[[effect]]["arm", "se(coef)"],
                 tolerance = 1e-10)
  }
})

test_that("rtrmst() stops when no events occur before tau", {
  expect_error(
    rtrmst(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 0.05, cform = ~ c1, m = 20
    ),
    "No events occurred before `tau`"
  )
})
