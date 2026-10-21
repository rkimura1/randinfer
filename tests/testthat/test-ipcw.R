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
  prep_true <- prepare_rmst(
    time, event, arm, tau = 20,
    tail = c(case1 = "none", case2 = "none"), timefix = TRUE
  )
  prep_false <- prepare_rmst(
    time, event, arm, tau = 20,
    tail = c(case1 = "none", case2 = "none"), timefix = FALSE
  )
  fitg_true <- calcghat(
    time = prep_true$time[arm == 1],
    event = prep_true$event[arm == 1],
    y_tau = pmin(prep_true$time[arm == 1], prep_true$tau)
  )
  fitg_false <- calcghat(
    time = prep_false$time[arm == 1],
    event = prep_false$event[arm == 1],
    y_tau = pmin(prep_false$time[arm == 1], prep_false$tau)
  )

  expect_equal(length(fitg_false$km_time), length(fitg_true$km_time) + 1)

  for (fix_near_ties in c(TRUE, FALSE)) {
    prep <- prepare_rmst(
      time, event, arm, tau = 20,
      tail = c(case1 = "none", case2 = "none"),
      timefix = fix_near_ties
    )
    fit <- ipcw(
      time = prep$time,
      event = prep$event,
      arm = arm,
      beta0 = 0,
      covdf = covdf,
      cform = ~ c1 + c2,
      by_arm = TRUE,
      tau = prep$tau,
      effect = "dRMST"
    )

    expect_true(all(is.finite(fit$score_contrib)))
    expect_true(all(is.finite(fit$bread)))
    expect_true(all(is.finite(fit$meat)))
  }
})
