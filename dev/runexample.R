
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

library(survival)
library(survminer)
ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")


a <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2, tau = 20,
  alternative = "less", margin = 0, weight = "n", p = 0.7, handling_obs = "extend_to_tau",
  handling_rerand = "extend_to_tau",
  est = "str_drmst", m = 50)
a
a$case_trt1


# superiority test based on adjusted dRMST
rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  alternative = "greater", margin = 0, use_z = TRUE, p = 0.7, tau = 50,
  est = "adj_drmst", m = 100
)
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
a
a2 <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  alternative = "greater", margin = 0, p = 0.7,
  est = "adj_loghr", m = 100
)

rbci(
  trt0 = trt0, trt1 = a$rerand_trt1, rdist = a$rdist, sobs = a$zstat, se_rdist = a$se_rdist,
  l_init = -30, u_init = 30
)

rbci(
  trt0 = trt0, trt1 = a2$rerand_trt1, rdist = a2$rdist, sobs = a2$estimate, se_rdist = 1,
  l_init = -30, u_init = 30
)

#
a <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2 + c3, tau = 1000,
  alternative = "less", margin = 0, weight = "mh", p = 0.7, handling_obs = "extend_to_tau",
  est = "str_drmst", m = 50)
a
rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2, tau = 20,
  alternative = "less", margin = 0, weight = "mh", p = 0.7, handling_obs = "extend_to_tau",
  est = "str_drmst", m = 50)



a <- rerandtest(
  data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
  rand = "minimization", rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  alternative = "greater", margin = 0, use_z = TRUE, p = 0.7,
  est = "str_maxcombo", m = 100
)
a


as.numeric(strata(covmat))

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
           title="", xlab="", ylab="", censor=TRUE,
           legend.title = "",
           legend=c(.8,.8), palette = "nejm")
rmst2(time = outcome, status = event, arm = trt0, tau = 3, covariates = NULL)


rmst2(time=outcome, status=event, arm=trt0,
      tau=20, covariates=covmat)

summary(coxph(Surv(outcome, event) ~ trt0 +
                        covmat$c1 + covmat$c2 + covmat$c3))$coefficients
summary(coxph(Surv(outcome, event) ~ trt0 + c1 + c2 + c3, data = covmat))$coefficients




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
  rform = ~ c1 + c2 + c3, family = "gaussian", margin = 0, bsize = 4,
  alternative = "greater", m = 100, use_z = TRUE
)

a <- rqlm(outcome ~ trt0 + c1 + c2 + c3, family=gaussian, data=NULL)["trt0","coef"]
summary(glm(outcome ~ trt0 + c1 + c2 + c3, family = binomial, data=NULL))$coefficients

rt_cate(data=df, response=outcome, trt0=trt0, cov=covmat, rand = "strblock",
        rform=~c1+c2+c3, family="binomial", margin = 0, m=500)

c <- rt_cate(response=outcome, trt0=trt0, cov=covmat, rand = "simple",
             rform=~c1+c2+c3, family="poisson", margin = 0, m=200, zstat=TRUE)
c
d <- rt_cate(response=outcome, trt0=trt0, cov=covmat, rand = "simple",
             rform=~c1+c2+c3, family="gaussian", margin = 0, m=200, zstat=TRUE)



# # #
# k <- rbci(trt0=trt0, trt1=a$rerand_trt1, rdist=a$rdist, l_init=-30, u_init=30,
#      sobs=a$estimate, print_log=FALSE)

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


# 推定失敗時のnの除外割合
tab <- table(x$strata)
ratio <- rowMeans(x$nlos_trt1) / (as.numeric(tab) * x$m)
names(ratio) <- names(tab)
pos <- which(ratio != 0)
if (length(pos) > 0) {
  per_stratum <- sprintf(
    "%.*g%% in stratum %s",
    1, 100 * ratio[pos],
    names(ratio)[pos]
  )
  cli::cli_text(
    "- In the re-randomized datasets, the average proportion of
        excluded subjects (because dRMST could not be calculated) was
        {cli::cli_vec(per_stratum)}."
  )
}
