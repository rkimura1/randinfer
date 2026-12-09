d <- surv_data()
covdf <- d[, c("c1", "c2", "c3")]

str_data <- function(time2, event2, trt2) {
  list(
    time = c(d$time, time2),
    event = c(d$event, event2),
    trt = c(d$trt, trt2),
    covdf = data.frame(s = rep(1:2, c(nrow(d), length(time2))))
  )
}

fit_str <- function(x, ...) {
  set.seed(1)
  rtrmst_str(
    time = x$time, event = x$event, trt = x$trt, covdf = x$covdf,
    tau = 12, sform = ~ s, rform = ~ s, rand = "strblock", bsize = 2,
    m = 20, ...
  )
}

test_that("rtrmst_str() runs with each method, weight and test statistic", {
  for (method in c("ipcw", "km")) {
    for (weight in c("n", "invvar", "equal", "mh")) {
      for (test in c("wald", "naive")) {
        set.seed(1)
        fit <- rtrmst_str(
          time = d$time, event = d$event, trt = d$trt, covdf = covdf,
          tau = 12, sform = ~ c1 + c2, method = method, weight = weight,
          m = 20, test = test
        )
        expect_rt_result(fit, "rtrmst_str")
      }
    }
  }
})

test_that("stratum-specific estimates agree with survRM2::rmst2()", {
  skip_if_not_installed("survRM2")
  for (method in c("km", "ipcw")) {
    set.seed(1)
    fit <- rtrmst_str(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 12, sform = ~ c1 + c2, method = method, m = 20
    )
    strata <- fit$config$strata
    for (k in sort(unique(strata))) {
      i <- strata == k
      ref <- survRM2::rmst2(d$time[i], d$event[i], d$trt[i], tau = 12)
      est <- ref$RMST.arm1$rmst[["Est."]] - ref$RMST.arm0$rmst[["Est."]]
      expect_equal(fit$fit_by_stratum$sub_estimate[k], est,
                   tolerance = 1e-10)
      if (method == "km") {
        se <- sqrt(ref$RMST.arm1$rmst[["se"]]^2 +
                     ref$RMST.arm0$rmst[["se"]]^2)
        expect_equal(fit$fit_by_stratum$sub_se[k], se, tolerance = 1e-10)
      }
    }
  }
})

test_that("the pooled estimate is the weighted mean of stratum estimates", {
  for (weight in c("n", "invvar", "equal", "mh")) {
    set.seed(1)
    fit <- rtrmst_str(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 12, sform = ~ c1 + c2, method = "km", weight = weight, m = 20
    )
    strata <- fit$config$strata
    est <- fit$fit_by_stratum$sub_estimate
    v <- fit$fit_by_stratum$sub_se^2
    n1 <- as.vector(tapply(d$trt == 1, strata, sum))
    n0 <- as.vector(tapply(d$trt == 0, strata, sum))
    w <- switch(weight,
      n = n1 + n0,
      invvar = 1 / v,
      equal = rep(1, length(est)),
      mh = n1 * n0 / (n1 + n0)
    )
    expect_equal(fit$res0$est, sum(w * est) / sum(w), tolerance = 1e-10)
    expect_equal(fit$res0$se_greenwood, sqrt(sum(w^2 * v)) / sum(w),
                 tolerance = 1e-10)
  }
})

test_that("invvar excludes strata with no events before tau", {
  x <- str_data(time2 = 15 + 1:20, event2 = rep(1, 20), trt2 = rep(0:1, 10))
  for (method in c("ipcw", "km")) {
    expect_warning(
      expect_warning(
        fit <- fit_str(x, method = method, weight = "invvar"),
        "zero variance estimate"
      ),
      "excluded in 100%"
    )
    expect_equal(fit$fit_by_stratum$ws_obs[[2]], 0)
    expect_equal(fit$res0$est, fit$fit_by_stratum$sub_estimate[1])
  }
  # other weights keep the stratum
  expect_no_warning(fit <- fit_str(x, method = "km", weight = "n"))
  expect_gt(fit$fit_by_stratum$ws_obs[[2]], 0)
})

test_that("strata with an empty arm are excluded with a warning", {
  x <- str_data(time2 = 1:20, event2 = rep(1, 20), trt2 = rep(1, 20))
  expect_warning(
    fit <- fit_str(x, method = "ipcw"),
    "Strata with an empty arm"
  )
  expect_equal(fit$fit_by_stratum$ws_obs[[2]], 0)
})

test_that("rtrmst_str() stops for case 2 without tail handling", {
  x <- str_data(
    time2 = rep(1:10, each = 2),
    event2 = rep(c(0, 1), 10),
    trt2 = rep(0:1, 10)
  )
  expect_error(
    fit_str(x, method = "ipcw"),
    "All observations in at least one arm of a stratum are censored"
  )
})

test_that("rtrmst_str() stops when no strata are available", {
  set.seed(1)
  expect_error(
    rtrmst_str(
      time = d$time, event = d$event, trt = d$trt,
      covdf = data.frame(s = d$trt), tau = 12, sform = ~ s, m = 20
    ),
    "No strata are available for analysis"
  )
})

test_that("rtrmst_str() stops when no events occur before tau", {
  expect_error(
    rtrmst_str(
      time = d$time, event = d$event, trt = d$trt, covdf = covdf,
      tau = 0.05, sform = ~ c1, m = 20
    ),
    "No events occurred before `tau`"
  )
})
