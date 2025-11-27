
# survival plots
library(survival)
library(survminer)

event <- c(1, 1, 1, 0)
outcome <- c(1, 2, 3, 4)
trt0 <- c(1, 1, 0, 0)
df <- data.frame(outcome, event, trt0)
ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
          title= "", xlab="", ylab="", censor=TRUE,
          legend.title = "", legend=c(.8,.8), palette = "nejm")

event <- c(1, 0, 1, 1)
df <- data.frame(outcome, event, trt0)
ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")

event <- c(1, 0, 1, 0)
df <- data.frame(outcome, event, trt0)
ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")


test_that("one arm", {
  event <- c(1, 1, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 1, 1)
  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 2)
  expect_equal(out$case, 3)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "at least one group does not contain any subjects")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 3)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "at least one group does not contain any subjects")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 3)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "at least one group does not contain any subjects")
}
)

test_that("both event", {
  event <- c(1, 1, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)
  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 2)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 2)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 4)
  expect_equal(out$note, paste(
    "since the longest observed events were shorter than tau,",
    "tau was set to the longest observed time"
  )
  )

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 3)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 2)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 4)
  expect_equal(out$note, paste(
    "since the longest observed events were shorter than tau,",
    "tau was set to the longest observed time"
  )
  )
}
)

test_that("event for trt0=1, censored for trt0=0, event < censored", {
  event <- c(1, 1, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)
  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 2)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 2, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 3)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 5)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  )
  )
}
)

test_that("event for trt0=0, censored for trt0=1, censored < event", {
  event <- c(1, 0, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")


  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  )
  )

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 5)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  )
  )
}
)

test_that("censored for both trt0=0 and trt0=1", {
  event <- c(1, 0, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(1, 1, 0, 0)

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plots were extended to tau (method 2)")


  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 0))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  )
  )

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 5)
  expect_equal(out$note, paste(
    "the longest censored time in both arms was switched",
    "to an event (Method 3)"
  )
  )
}
)



test_that("event for trt0=1, censored for trt0=0, censored < event", {
  event <- c(1, 1, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(0, 0, 1, 1)
  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 2)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 2, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=1 was extended to tau (method 2)")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 1, method = 3)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 1)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 0)
  expect_equal(out$time, outcome)
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "OK")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 5)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 1 was switched",
    "to an event (Method 3)"
  )
  )
}
)

test_that("event for trt0=0, censored for trt0=1, event < censored", {
  event <- c(1, 0, 1, 1)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(0, 0, 1, 1)

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")


  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  )
  )

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 5)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  )
  )
}
)

test_that("censored for both trt0=0 and trt0=1", {
  event <- c(1, 0, 1, 0)
  outcome <- c(1, 2, 3, 4)
  trt0 <- c(0, 0, 1, 1)

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 3, 3, 4))
  expect_equal(out$event, event)
  expect_equal(out$tau, 3)
  expect_equal(out$note, "the KM plot in arm=0 was extended to tau (method 2)")

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 2)
  expect_equal(out$case, 1)
  expect_equal(out$time, c(1, 5, 3, 5))
  expect_equal(out$event, event)
  expect_equal(out$tau, 5)
  expect_equal(out$note, "the KM plots were extended to tau (method 2)")


  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 3, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 0))
  expect_equal(out$tau, 3)
  expect_equal(out$note, paste(
    "the longest censored time in arm = 0 was switched",
    "to an event (Method 3)"
  )
  )

  out <- check_rmst(time=outcome, event=event,
                    arm=trt0, tau = 5, method = 3)
  expect_equal(out$case, 1)
  expect_equal(out$time, outcome)
  expect_equal(out$event, c(1, 1, 1, 1))
  expect_equal(out$tau, 5)
  expect_equal(out$note, paste(
    "the longest censored time in both arms was switched",
    "to an event (Method 3)"
  )
  )
}
)


set.seed(1234)
n <- 30
# Generate covariates and treatment assignment
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
trt0 <- trtps(~ c1 + c2 + c3,
              data = data.frame(c1, c2, c3),
              ntrt = 2, p = 0.7
)

# Simulate survival time
beta0 <- 0.5
beta1 <- 0.5
r <- -1
eps <- 0
lam0 <- 0.4 * exp(beta0 * trt0 + r * c1 + r * c2 + r * c3)
lam1 <- 0.4 * exp(beta1 * trt0 + r * c1 + r * c2 + r * c3)
x <- rexp(n, rate = 1)
etime <- numeric(n)

for (j in 1:n) {
  if (x[j] <= lam0[j] * eps) {
    etime[j] <- x[j] / lam0[j]
  } else {
    etime[j] <- eps + (x[j] - lam0[j] * eps) / lam1[j]
  }
}
ctime <- runif(n, min = 0, max = 10)
outcome <- ifelse(ctime < etime, ctime, etime)
event <- ifelse(ctime < etime, 0, 1)
covmat <- data.frame(c1, c2, c3)
df <- data.frame(trt0, c1, c2, c3, event, outcome)

ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")

# superiority test based on adjusted dRMST
a1 <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "simple", p=0.7, rform = ~ c1 + c2 + c3, method = 2,
  est = "adj_drmst", m = 20, tau = 7
)

a2 <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "simple", p=0.7, rform = ~ c1 + c2 + c3, method = 3,
  est = "adj_drmst", m = 20, tau = 7
)
a1
a2
a1$rdist
a2$rdist

print(a1)
