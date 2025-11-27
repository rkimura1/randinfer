# デバッグ用、そのうちtestthat使うかも
set.seed(1234)
n <- 50
# Generate covariates and treatment assignment
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
trt0 <- trtps(~ c1 + c2 + c3, data = data.frame(c1, c2, c3), ntrt = 2, p = 0.7)
# trt0 <- sbrand(~ c1 + c2 + c3, data = data.frame(c1, c2, c3), ntrt = 2, bsize = 2)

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
ctime <- runif(n, min = 20, max = 40)
outcome <- ifelse(ctime < etime, ctime, etime)
event <- ifelse(ctime < etime, 0, 1)
df <- data.frame(trt0, c1, c2, c3, event, outcome)
covmat <- data.frame(c1, c2, c3)

m <- 30000
tmp <- matrix(nrow=n, ncol=m)
system.time(
  for (i in 1:m){
    tmp[, i] <- gentrt(
      rand = "minimization", trt0 = trt0, cov = covmat, rform = ~c1+c2+c3,
      bsize = 2, p = 0.7, n = n, m = 1
    )
  }
)
system.time(
    tmp2 <- gentrt(
      rand = "minimization", trt0 = trt0, cov = covmat, rform = ~c1+c2+c3,
      bsize = 2, p = 0.7, n = n, m = m
    )
)

# superiority test based on adjusted dRMST
# a1 <- rerandtest(data=df, time=outcome, event=event, trt0=trt0, cov=covmat,
#                  rand="minimization", rform=~c1+c2+c3, cform=~c1,
#                  est="adj_drmst", w="equal", m=500, tau=20)
# print(a1)
# randomization-based 95% confidence interval
# rbci(trt0=trt0, trt1=a1$rerand_trt1, rdist=a1$rdist, sobs=a1$estimate,
#      l.init=-30, u.init=30)
#
# non-inferiority test with margin = 2 based on stratified dRMST using inverse-variance weights
# a2 <- rerandtest(data=df, time=outcome, event=event, trt0=trt0, cov=covmat, margin=2,
#                  rand="minimization", rform=~c1+c2+c3, cform=~c1,
#                  est="adj_drmst", w="invvar", m=500, tau=20)
# print(a2)
#
# check the re-randomization distributions
# hist(a1$rdist)
# hist(a2$ninf_rdist1) # modified GW method
# hist(a2$ninf_rdist2, add=TRUE) # simple method
#
a <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  alternative = "greater", margin = 0, use_z = TRUE, p = 0.7,
  est = "adj_loghr", m = 100
)

a2 <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  alternative = "greater", margin = 0, p=0.7,
  est = "adj_loghr", m = 100
)

rbci(
  trt0 = trt0, trt1 = a$rerand_trt1, rdist = a$rdist, sobs = a$zstat, se_rdist = a$se_rdist,
  l.init = -30, u.init = 30
)

rbci(
  trt0 = trt0, trt1 = a2$rerand_trt1, rdist = a2$rdist, sobs = a2$estimate, se_rdist = 1,
  l.init = -30, u.init = 30
)

#
rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2, tau = 30,
  alternative = "less", margin = 0, weight = "mh", p=0.7,
  est = "str_drmst", m = 50
)

rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2, tau = 30,
  alternative = "less", margin = 0, weight = "mh", p=0.7,
  est = "adj_drmst", m = 50
)

# rmst2(time=outcome, status=event, arm=trt0,
#       tau=20, covariates=covmat)
#
# summary(coxph(Surv(outcome, event) ~ trt0 +
#                         covmat$c1 + covmat$c2 + covmat$c3))$coefficients
# summary(coxph(Surv(outcome, event) ~ trt0 + c1 + c2 + c3, data = covmat))$coefficients


# # #
# k <- rbci(trt0=trt0, trt1=a$rerand_trt1, rdist=a$rdist, l.init=-30, u.init=30,
#      sobs=a$estimate, print.log=FALSE)

# strata <- as.numeric(strata(covmat))

# sblockrand <- function(strata, block.sizes){
#   n <- length(strata)
#   trt <- numeric(n)
#   nstrata <- max(strata)
#   br <- vector("list", length = nstrata)
#
#   for (k in 1:nstrata){
#     idx <- which(strata == k)
#     n_k <- length(idx)
#     br_k <- blockrand(n = n_k, num.levels = 2,
#                       levels = c(1,0),
#                       stratum = k,
#                       block.sizes = block.sizes)
#     trt[idx] <- as.numeric(as.character(br_k$treatment[1:n_k]))
#
#     br[[k]] <- br_k[1:n_k, c("stratum", "block.size", "treatment")]
#     br[[k]]$idx <- idx
#   }
#
#   list(trt = trt, by.str = br)
# }


# set.seed(123)
# Time comparison for n=500

# # 42.94
# system.time({
#   for (i in 1:5000) {
#     trt0 <- trtps(~ c1 + c2 + c3, data = data.frame(c1, c2, c3), ntrt = 2, p = 0.7)
#   }
# })
#
# # 0.19
# system.time({
#   for (i in 1:5000) {
#     trt1 <- sample(sample(c(0, 1), n, replace = TRUE, prob = c(1/2, 1/2)), replace = FALSE)
#   }
# })
#
# #  8.61
# system.time({
#   for (i in 1:5000) {
#     trt1 <- sbrand(~c1+c2+c3, data=covmat, bsize=2, ntrt=2)$trt
#   }
# })
#
# # 15.53, using blockrand package
# system.time({
#   for (i in 1:5000) {
#     trt1 <- sblockrand(strata, block.sizes=2)$trt
#   }
# })


# # 11.24
# system.time({
#   for (i in 1:10) {
#     a <- rerandtest(time=outcome, event=event, trt0=trt0, cov=covmat, rand = "ps",
#                     strat_formula=~c1+c2+c3, est="str_drmst", weight="equal", m=50, tau=20)  }
# })
#
# # 6.72
# system.time({
#   for (i in 1:10) {
#     a <- rerandtest(time=outcome, event=event, trt0=trt0, cov=covmat, rand = "simple",
#                     strat_formula=~c1+c2+c3, est="str_drmst", weight="equal", m=50, tau=20)  }
# })
#
# # 7.56
# system.time({
#   for (i in 1:10) {
#     a <- rerandtest(time=outcome, event=event, trt0=trt0, cov=covmat, rand = "strblock",
#                     strat_formula=~c1+c2+c3, est="str_drmst", weight="equal", m=50, tau=20)  }
# })
