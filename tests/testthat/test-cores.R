skip_on_cran()
skip_if_not(is_checking())

d <- surv_data()
covdf <- d[, c("c1", "c2", "c3")]
b <- bin_data()

expect_same_with_cores <- function(f, ...) {
  set.seed(1)
  fit1 <- f(..., m = 20, cores = 1)
  set.seed(1)
  fit2 <- f(..., m = 20, cores = 2)
  expect_identical(fit2$res0, fit1$res0)
  expect_identical(fit2$rt, fit1$rt)
  fit2
}

test_that("rtloghr() gives the same results with 1 and 2 cores", {
  expect_same_with_cores(
    rtloghr, time = d$time, event = d$event, trt = d$trt, covdf = covdf,
    cform = ~ c1 + c2 + c3
  )
})

test_that("rtrmst() gives the same results with 1 and 2 cores", {
  expect_same_with_cores(
    rtrmst, time = d$time, event = d$event, trt = d$trt, covdf = covdf,
    tau = 24, cform = ~ c1 + c2 + c3
  )
})

test_that("rtrmst_str() gives the same results with 1 and 2 cores", {
  for (method in c("ipcw", "km")) {
    set.seed(1)
    fit1 <- rtrmst_str(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 12, sform = ~ c1 + c2, method = method, m = 20, cores = 1
    )
    set.seed(1)
    fit2 <- rtrmst_str(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 12, sform = ~ c1 + c2, method = method, m = 20, cores = 2
    )
    expect_identical(fit2$res0, fit1$res0)
    expect_identical(fit2$rt, fit1$rt)
    expect_identical(fit2$fit_by_stratum, fit1$fit_by_stratum)
  }
})

test_that("rtrisk() gives the same results with 1 and 2 cores", {
  expect_same_with_cores(
    rtrisk, response = b$response, trt = b$trt,
    covdf = b[, c("c1", "c2", "c3")], cform = ~ c1 + c2 + c3
  )
})
