# デバッグ用
set.seed(1234)
n <- 50

# Generate covariates and treatment assignment
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
covmat <- data.frame(c1, c2, c3)
trt0 <- sbrand(~ c1 + c2 + c3, data = covmat, ntrt = 2, bsize = 2)$trt

# Generate binary outcome
h0 <- 0.3
beta0 <- 0.1
r <- 0.1
p <- h0 + beta0 * trt0 + r * c1 + r * c2 + r * c3
outcome <- rbinom(n = n, size = 1, prob = p)
mean(outcome)
df <- data.frame(trt0, c1, c2, c3, outcome)

# superiority test based on adjusted risk diff
rt_cate(
  data = df, response = outcome, trt0 = trt0, cov = covmat, rand = "strblock",
  rform = ~ c1 + c2 + c3, family = "gaussian", margin = 0,
  alternative = "greater", m = 500, use_z = TRUE
)

# a <- rqlm(outcome ~ trt0 + c1 + c2 + c3, family=gaussian, data=NULL)["trt0","coef"]
# summary(glm(outcome ~ trt0 + c1 + c2 + c3, family = binomial, data=NULL))$coefficients

# rt_cate(data=df, response=outcome, trt0=trt0, cov=covmat, rand = "strblock",
#         rform=~c1+c2+c3, family="binomial", margin = 0,
#         alternative="all", m=500)

# c <- rt_cate(response=outcome, trt0=trt0, cov=covmat, rand = "simple",
#              rform=~c1+c2+c3, family="poisson", margin = 0,
#              alternative="all", m=200, zstat=TRUE)
# c
# d <- rt_cate(response=outcome, trt0=trt0, cov=covmat, rand = "simple",
#               rform=~c1+c2+c3, family="gaussian", margin = 0,
#               alternative="all", m=200, zstat=TRUE)
