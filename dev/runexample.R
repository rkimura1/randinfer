
set.seed(12345)
n <- 50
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
lam0 <- 0.2 * exp(beta0 * trt0 + r * c1 + r * c2 + r * c3)
lam1 <- 0.2 * exp(beta1 * trt0 + r * c1 + r * c2 + r * c3)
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

ggsurvplot(survfit(Surv(outcome, event)~trt0, data=df, conf.type="log-log"),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm",
           conf.int = TRUE)


dat <- read.csv("./sstr50a2.csv")
covdf <- dat[dat$rep==1, ]
outcome <- covdf$outcome
event <- covdf$event
trt0 <- covdf$trt0

# superiority test based on log-HR estimated by Cox model.
a1 <- rtloghr(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7, m = 200, alternative = "less",
  rform = ~ c1 + c2 + c3
)
print(a1)

a1 <- sfun(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7, m = 2000, alternative = "less",
  rform = ~ c1 + c2 + c3
)

a1
source("dev/rbci_nc.R")
rbci_nc(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  cform = ~ c1 + c2 + c3,
  res0 = a1$res0, rt = a1$rt, print_log = TRUE,
  l_init = -20, u_init = 20)

# randomization-based 95% confidence interval
rbci(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt, use_z=FALSE,
  l_init = -30, u_init = 30,
)

rbci2(
  time = outcome, event = event, trt0 = trt0, covdf = covdf,
  cform = ~ c1 + c2 + c3,
  res0 = a1$res0, rt = a1$rt, print_log = TRUE,
  l_init = -2, u_init = 2)

system.time(
  test <- rbci3(
    time = outcome, event = event, trt0 = trt0, covdf = covdf,
    cform = ~ c1 + c2 + c3,
    res0 = a1$res0, rt = a1$rt,
    l_init = -4, u_init = 4, print_log = TRUE)
)
test

system.time(
  test <- rbci3_sim(
    time = outcome, event = event, trt0 = trt0, covdf = covdf,
    cform = ~ c1 + c2 + c3,
    res0 = a1$res0, rt = a1$rt, truebeta = -0.5,
    l_init = -4, u_init = 4, print_log = TRUE)
)
test

out <- checkmonos(
  time = outcome,
  event = event,
  trt0 = trt0,
  covdf = covdf,
  rform = ~ c1 + c2,
  cform = ~ c1 + c2,
  margins = seq(-20, 20, by = 1),
  m = 100,
  rand = "minimization",
  p = 0.7,
  alternative = "greater",
  seed = 123
)

out$summary
out$reference_zscore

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


summary(coxph(Surv(outcome, event) ~ trt0 + c1 + c2 + c3,
              data = df))$coefficients

est <- coxph(Surv(outcome, event) ~ trt0 + c1 + c2 + c3,
             data = df)
est
est$coefficients
est$coefficients[2] <- -0.1

coxph(Surv(outcome, event) ~ trt0 + c1 + c2 + c3,
      data = df, init=est$coefficients, iter.max=0)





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



data(exdata02)
rqlm(y ~ x1 + x2 + x3 + x4, data=exdata02, family=gaussian)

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

rbci2(
  trt0 = trt0, res0 = a1$res0, rt = a1$rt,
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
