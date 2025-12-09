# survival plots
# library(survival)
# library(survminer)

# event <- c(1, 1, 1, 0)
# outcome <- c(1, 2, 3, 4)
# trt0 <- c(1, 1, 0, 0)
# df <- data.frame(outcome, event, trt0)
# ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
#           title= "", xlab="", ylab="", censor=TRUE,
#           legend.title = "", legend=c(.8,.8), palette = "nejm")
#
# event <- c(1, 0, 1, 1)
# df <- data.frame(outcome, event, trt0)
# ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
#            title= "", xlab="", ylab="", censor=TRUE,
#            legend.title = "", legend=c(.8,.8), palette = "nejm")
#
# event <- c(1, 0, 1, 0)
# df <- data.frame(outcome, event, trt0)
# ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
#            title= "", xlab="", ylab="", censor=TRUE,
#            legend.title = "", legend=c(.8,.8), palette = "nejm")

# rmst2(
#   time = outcome, status = event,
#   arm = trt0, tau = 3, covariates = NULL
# )

test_that("one arm", {
  event <- c(1, 1, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 1, 1)
  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "extend_to_tau"
  )
  expect_equal(out$case, 3)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "at least one group does not contain any subjects")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 3)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "at least one group does not contain any subjects")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 3)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "at least one group does not contain any subjects")
})

test_that("both event", {
  event <- c(1, 1, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)
  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "extend_to_tau"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 2)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 4)
  expect_equal(out$note, paste(
    "since the longest observed events were shorter than tau,",
    "tau was set to the longest observed time"
  ))

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "switch_to_event"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 2)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 4)
  expect_equal(out$note, paste(
    "since the longest observed events were shorter than tau,",
    "tau was set to the longest observed time"
  ))
})

test_that("event for trt0=1, censored for trt0=0, event < censored", {
  event <- c(1, 1, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)
  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "extend_to_tau"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 2, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "switch_to_event"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, max(outcome))
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  ))
})

test_that("event for trt0=0, censored for trt0=1, censored < event", {
  event <- c(1, 0, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")


  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  ))

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, max(outcome))
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  ))
})

test_that("censored for both trt0=0 and trt0=1", {
  event <- c(1, 0, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plots were extended to tau (method 2)")


  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 0))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  ))

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, max(outcome))
  expect_equal(out$note, paste(
    "the longest censored time in both arms was switched",
    "to an event (Method 3)"
  ))
})

test_that("event for trt0=1, censored for trt0=0, censored < event", {
  event <- c(1, 1, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(0, 0, 1, 1)
  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "extend_to_tau"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 2, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 1, method = "switch_to_event"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, max(outcome))
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  ))
})

test_that("event for trt0=0, censored for trt0=1, event < censored", {
  event <- c(1, 0, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(0, 0, 1, 1)

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")


  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  ))

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, max(outcome))
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  ))
})

test_that("censored for both trt0=0 and trt0=1", {
  event <- c(1, 0, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(0, 0, 1, 1)

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "extend_to_tau"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plots were extended to tau (method 2)")


  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 3, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 0))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  ))

  out <- check_rmst(
    time = outcome, event = event,
    arm = trt0, tau = 5, method = "switch_to_event"
  )
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, max(outcome))
  expect_equal(out$note, paste(
    "the longest censored time in both arms was switched",
    "to an event (Method 3)"
  ))
})
