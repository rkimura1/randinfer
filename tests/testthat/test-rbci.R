d <- surv_data()
covdf <- d[, c("c1", "c2", "c3")]

set.seed(1)
fit <- rtloghr(
  time = d$time, event = d$event, trt = d$trt, covdf = covdf,
  cform = ~ c1 + c2 + c3, m = 20, test = "wald"
)

test_that("rbci() runs with each technique", {
  for (tech in c("grid", "bisection", "quantile")) {
    ci <- rbci(fit, tech = tech, range = c(-5, 5), ngrid = 51)
    expect_s3_class(ci, "rbci")
    expect_length(ci$ci, 2)
    expect_output(print(ci))
  }
})
