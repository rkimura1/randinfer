d <- surv_data()
covdf <- d[, c("c1", "c2", "c3")]

test_that("rtloghr() runs with each test statistic", {
  for (test in c("score", "wald", "naive")) {
    set.seed(1)
    fit <- rtloghr(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      cform = ~ c1 + c2 + c3, m = 20, test = test
    )
    expect_rt_result(fit, "rtloghr")
  }
})

test_that("rtloghr() runs with each randomization procedure", {
  args <- list(
    simple = list(rand = "simple"),
    permutation = list(rand = "permutation"),
    strblock = list(rand = "strblock", rform = ~ c1 + c2, bsize = 2),
    minimization = list(rand = "minimization", rform = ~ c1 + c2 + c3,
                        p = 0.7)
  )
  for (a in args) {
    set.seed(1)
    fit <- do.call(rtloghr, c(
      list(time = d$time, event = d$event, trt = d$trt, covdf = covdf,
           cform = ~ c1, m = 20),
      a
    ))
    expect_rt_result(fit, "rtloghr")
  }
})

test_that("rtloghr() agrees with coxph() with robust variance", {
  set.seed(1)
  fit <- rtloghr(
    time = d$time, event = d$event, trt = d$trt, covdf = covdf,
    cform = ~ c1 + c2 + c3, m = 20, test = "wald"
  )
  cx <- survival::coxph(
    survival::Surv(time, event) ~ trt + c1 + c2 + c3,
    data = d, robust = TRUE
  )
  expect_equal(fit$res0$est, unname(stats::coef(cx)["trt"]),
               tolerance = 1e-10)
  expect_equal(fit$res0$se_robust, sqrt(cx$var[1, 1]), tolerance = 1e-10)
})
