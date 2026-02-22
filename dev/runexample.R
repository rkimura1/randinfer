
set.seed(12345)
n <- 100
# Generate covariates and treatment assignment
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
covdf <- data.frame(c1, c2, c3)
trt0 <- trtps(
  ~ c1 + c2 + c3,
  data = covdf,
  ntrt = 2,
  p = 0.7
)

# Simulate survival time
beta0 <- -0.5
beta1 <- -0.5
r <- -0.5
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
df <- data.frame(outcome, trt0, event, covdf)

library(survival)
library(survminer)
ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")

# superiority test based on dRMST adjusted by IPCW approach.
a1 <- rtrmst(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7, m = 100,
  cov_adj = "reg",
  rform = ~ c1 + c2 + c3,
  tau = 30
)
print(a1)

# randomization-based 95% confidence interval
rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z=TRUE,
  l_init = -30, u_init = 30
)

rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z=FALSE,
  l_init = -30, u_init = 30
)

rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z=TRUE,
  denom_se = "se_rdist",
  l_init = -30, u_init = 30
)

# superiority test based on stratified dRMST with sample size weights.
a2 <- rtrmst(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7, m = 100,
  cov_adj = "str",
  rform = ~ c1 + c2 + c3,
  handling_obs = "extend_to_tau",
  tau = 30, weight = "n"
)
print(a2)

# non-inferiority test with margin = 2 based on adjusted dRMST
a3 <- rtrmst(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7, m = 100,
  cov_adj = "reg",
  rform = ~ c1 + c2 + c3,
  tau = 30,
  margin = 0.5
)
print(a3)

# check the re-randomization distributions
hist(a1$rt$z_trt1)
hist(a2$rt$z_trt1)
hist(a3$rt$z_trt1_shift1) # modified GW method
hist(a3$rt$z_trt1_shift2, add = TRUE) # simple method



# superiority test based on log-HR estimated by Cox model.
a1 <- rtloghr(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7, m = 100,
  rform = ~ c1 + c2 + c3
)
print(a1)

# randomization-based 95% confidence interval
rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z=TRUE, denom_se = "se_rdist",
  l_init = -30, u_init = 30
)





#######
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
set.seed(12345)
n <- 50

# Generate covariates and treatment assignment
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
covdf <- data.frame(c1, c2, c3)
trt0 <- sbrand(~ c1 + c2 + c3, data = covdf, ntrt = 2, bsize = 2)$trt

# Generate binary outcome
h0 <- 0.3
beta0 <- 0.1
r <- 0.1
p <- h0 + beta0 * trt0 + r * c1 + r * c2 + r * c3
outcome <- rbinom(n = n, size = 1, prob = p)

df <- data.frame(trt0, c1, c2, c3, outcome)
mean(outcome)

#' # superiority test based on log-OR via a logistic regression model
a1 <- rtlogor(
  response = outcome, trt0 = trt0, covdf = covdf,
  rand = "strblock", bsize = 2,
  rform = ~ c1 + c2 + c3, margin = 0,
  alternative = "greater", m = 500
)
a1

# superiority test based on log-RR via a modified poisson regression model
a1 <- rtrisk(
  response = outcome, trt0 = trt0, covdf = covdf, rand = "strblock",
  rform = ~ c1 + c2 + c3, family = "poisson", margin = 0, bsize = 2,
  alternative = "greater", m = 100, use_z = TRUE
)
a1

# superiority test based on RD via a modified least-squares regression:
a1 <- rtrisk(
  response = outcome, trt0 = trt0, covdf = covdf, rand = "strblock",
  rform = ~ c1 + c2 + c3, family = "gaussian", margin = 0, bsize = 2,
  alternative = "greater", m = 5000, use_z = TRUE
)
a1

a1

rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z = TRUE, shift_adj = TRUE,
  l_init = -5, u_init = 5
)
rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z = TRUE, shift_adj = FALSE,
  l_init = -5, u_init = 5
)
rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z = FALSE, shift_adj = TRUE,
  l_init = -5, u_init = 5
)
rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z = FALSE, shift_adj = FALSE,
  l_init = -5, u_init = 5
)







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
