test_that("IPCW handles near-tied times with and without time fixing", {
  near_ties <- c(1.3905461505055401, 1.3905462230183101)
  time <- c(
    near_ties, 5, 10, 15, 20, 25, 30,
    1, 2, 4, 8, 12, 18, 24, 30
  )
  event <- c(
    1, 1, 0, 1, 0, 1, 1, 1,
    1, 0, 1, 1, 0, 1, 1, 1
  )
  arm <- rep(c(1, 0), each = 8)
  covdf <- data.frame(
    c1 = rep(c(0, 1), 8),
    c2 = seq_along(time) / length(time)
  )

  fitg_true <- calcghat(
    time = time[arm == 1],
    event = event[arm == 1],
    y_tau = pmin(time[arm == 1], 20),
    timefix = TRUE
  )
  fitg_false <- calcghat(
    time = time[arm == 1],
    event = event[arm == 1],
    y_tau = pmin(time[arm == 1], 20),
    timefix = FALSE
  )

  expect_equal(length(fitg_false$km_time), length(fitg_true$km_time) + 1)

  for (fix_near_ties in c(TRUE, FALSE)) {
    fit <- ipcw(
      time = time,
      event = event,
      arm = arm,
      beta0 = 0,
      covdf = covdf,
      cform = ~ c1 + c2,
      by_arm = TRUE,
      tau = 20,
      estimand = "dRMST",
      timefix = fix_near_ties
    )

    expect_true(all(is.finite(fit$score_contrib)))
    expect_true(all(is.finite(fit$bread)))
    expect_true(all(is.finite(fit$meat)))
  }
})
