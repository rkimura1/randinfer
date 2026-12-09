d <- bin_data()
covdf <- d[, c("c1", "c2", "c3")]

test_that("rtrisk() runs with each effect and test statistic", {
  for (effect in c("RD", "log-RR", "log-OR")) {
    for (test in c("score", "wald", "naive")) {
      set.seed(1)
      fit <- rtrisk(
        response = d$response, trt = d$trt, covdf = covdf,
        cform = ~ c1 + c2 + c3, effect = effect, m = 20, test = test
      )
      expect_rt_result(fit, "rtrisk")
    }
  }
})

test_that("rtrisk() with model-based SE", {
  dd <- data.frame(y = d$response, trt = d$trt, covdf)

  set.seed(1)
  fit <- rtrisk(
    response = d$response, trt = d$trt, covdf = covdf,
    cform = ~ c1 + c2 + c3, effect = "log-OR", m = 20,
    test = "wald", se_type = "model"
  )
  g1 <- stats::glm(y ~ trt + c1 + c2 + c3, family = "binomial", data = dd)
  expect_equal(fit$config$se_type, "model")
  expect_equal(fit$res0$stat, summary(g1)$coefficients["trt", "z value"],
               tolerance = 1e-6)

  set.seed(1)
  fit <- rtrisk(
    response = d$response, trt = d$trt, covdf = covdf,
    cform = ~ c1 + c2 + c3, effect = "log-OR", m = 20,
    test = "score", se_type = "model"
  )
  g0 <- stats::glm(y ~ c1 + c2 + c3, family = "binomial", data = dd)
  rao <- stats::anova(g0, g1, test = "Rao")$Rao[2]
  expect_equal(unname(fit$res0$stat^2), rao, tolerance = 1e-6)
  expect_rt_result(fit, "rtrisk")

  set.seed(1)
  fit <- rtrisk(
    response = d$response, trt = d$trt, covdf = covdf,
    cform = ~ c1 + c2 + c3, effect = "RD", m = 20,
    test = "wald", se_type = "model"
  )
  l1 <- stats::lm(y ~ trt + c1 + c2 + c3, data = dd)
  expect_equal(fit$res0$stat, summary(l1)$coefficients["trt", "t value"],
               tolerance = 1e-10)
})
