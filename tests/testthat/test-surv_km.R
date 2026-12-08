expect_same_km <- function(time, status) {
  km <- surv_km(time = time, status = status)
  sf <- survival::survfit(survival::Surv(time, status) ~ 1, timefix = FALSE)
  expect_equal(km$time, sf$time)
  expect_equal(km$n_risk, sf$n.risk)
  expect_equal(km$n_event, sf$n.event)
  expect_equal(km$surv, sf$surv)
}

test_that("surv_km() agrees with survfit() in edge cases", {
  # ties between events and censoring
  expect_same_km(c(2, 3, 3, 3, 5, 7), c(1, 0, 1, 1, 1, 0))
  # events and censoring at time 0
  expect_same_km(c(0, 0, 0, 1, 2, 4), c(1, 0, 1, 1, 0, 1))
  # all censored, all events
  expect_same_km(c(1, 2, 2, 5), c(0, 0, 0, 0))
  expect_same_km(c(1, 2, 2, 5), c(1, 1, 1, 1))
  # one participant, one distinct time
  expect_same_km(3, 1)
  expect_same_km(c(3, 3, 3), c(1, 0, 1))
})

test_that("surv_km() agrees with survfit() for the censoring distribution", {
  set.seed(1)
  for (i in 1:30) {
    n <- sample(2:50, 1)
    time <- round(stats::rexp(n, 0.2))
    event <- stats::rbinom(n, 1, 0.7)
    expect_same_km(time, event)
    expect_same_km(time, 1 - event)
  }
})
