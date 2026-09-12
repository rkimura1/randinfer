set.seed(12345)
n <- 100
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 2, 1 / 2))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
covdf <- data.frame(c1, c2, c3)
trt0 <- sbrand(
  ~ c1 + c2 + c3,
  data = covdf,
  narm = 2,
  bsize = 2
)$trt

b_trt <- 0.15
b_cov <- 0.15
prob <- 0.1 + b_trt * trt0 + b_cov * c1 + b_cov * c2 + b_cov * c3
response <- rbinom(n = n, size = 1, prob = prob)

ex_bin <- data.frame(response, trt0, covdf)

usethis::use_data(ex_bin, overwrite = TRUE)
