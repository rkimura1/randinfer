set.seed(12345)
n <- 100
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 2, 1 / 2))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
covdf <- data.frame(c1, c2, c3)
trt0 <- psrand(
  ~ c1 + c2 + c3,
  data = covdf,
  narm = 2,
  p = 0.7
)

b_trt <- -0.5
b_cov <- -0.5
rate <- 0.2 * exp(b_trt * trt0 + b_cov * c1 + b_cov * c2 + b_cov * c3)
etime <- rexp(n, rate = rate)
ctime <- runif(n, min = 3, max = 40)
time <- ifelse(ctime < etime, ctime, etime)
event <- ifelse(ctime < etime, 0, 1)

ex_surv <- data.frame(time, event, trt0, covdf)

usethis::use_data(ex_surv, overwrite = TRUE)
