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
