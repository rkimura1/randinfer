data("ex_surv")
covdf <- ex_surv[, c("c1", "c2", "c3")]
trtmat <- matrix(NA, 100, 100)
# nm行列を明示したい
for (i in 1:100) {
  trtmat[, i] <- psrand(~ c1 + c2 + c3,
                        data = covdf,
                        narm = 2,
                        p = 0.7)
}

fit <- rtloghr(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  rand = "minimization",
  p = 0.7,
  m = 100,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  alternative = "less",
  # trtmat = trtmat
)
print(fit)

library(survival)
library(survminer)

ggsurvplot(survfit(Surv(time, event) ~ trt0, data = df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")

a1_score <- rtloghr(
  time = time, event = event, trt0 = trt0, covdf = covdf, beta0 = -0.1,
  rand = "minimization", p = 0.7, m = 2000, alternative = "less",
  rform = ~ c1 + c2 + c3, test = "score", cores = 5, strat = TRUE
)
print(a1_score)

# rtloghr: Wald statistic with permutation
a1_wald <- rtloghr(
  time = time, event = event, trt0 = trt0, covdf = covdf, beta0 = 0,
  rand = "permutation", m = 500, alternative = "two_sided",
  rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  test = "wald"
)
print(a1_wald)

# rtloghr: unstandardized statistic with stratified block randomization
a1_naive <- rtloghr(
  time = time, event = event, trt0 = trt0, covdf = covdf, beta0 = 0,
  rand = "strblock", bsize = 2, m = 500, alternative = "greater",
  rform = ~ c1 + c2 + c3, cform = ~ c1 + c2 + c3,
  test = "naive"
)
print(a1_naive)

# rtloghr: stratified Cox model
a1_strat <- rtloghr(
  time = time, event = event, trt0 = trt0, covdf = covdf, beta0 = -0.1,
  rand = "minimization", p = 0.7, m = 500, alternative = "less",
  rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  test = "score", strat = TRUE
)
print(a1_strat)

# randomization-based confidence intervals
ci1_grid <- rbci(
  a1_score, tech = "grid", range = c(-2, 2), ngrid = 101,
  conf_level = 0.95
)
ci1_grid

ci1_bisection <- rbci(
  a1, tech = "bisection", range = c(-2, 2), tol = 0.001,
  conf_level = 0.95
)
ci1_bisection

ci1_quantile <- rbci(
  a1, tech = "quantile", conf_level = 0.95
)
ci1_quantile

### ある層内でn=1
ex_surv50 <- ex_surv[1:50,]
covdf50 <- ex_surv50[, c("c1", "c2", "c3")]

a2_wald <- rtrmst_str(
  time = ex_surv50$time,
  event = ex_surv50$event,
  trt = ex_surv50$trt,
  covdf = covdf50,
  rand = "minimization", p = 0.7, m = 100, test = "wald",
  rform = ~ c1 + c2 + c3,
  tau = 30,
  beta0 = 0.5,
  handling_obs = "extend_to_tau"
)
a2_wald



rbci(a2_wald, tech = "grid", range = c(-10, 10), ngrid = 101)
rbci(a2_wald, tech = "bisection", range = c(-10, 10))

fit <- rtloghr(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  rand = "minimization",
  p = 0.7,
  m = 100,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  alternative = "less",
  trtmat = trtmat
)
print(fit)

# rtrmst: score statistic with a common censoring model
a2_score <- rtrmst(
  time = time, event = event, trt0 = trt0, covdf = covdf,
  rand = "permutation", m = 500, test = "score",
  rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  tau = 20, by_arm = FALSE, beta0 = 0,
  alternative = "two_sided", cores = 5
)
print(a2_score)
rbci(a2_score, tech = "grid", range = c(-20, 20), ngrid = 1001)

# rtrmst: unstandardized statistic and switch-to-event handling
a2_naive <- rtrmst(
  time = time, event = event, trt0 = trt0, covdf = covdf,
  rand = "strblock", bsize = 2, m = 100, test = "naive",
  rform = ~ c1 + c2 + c3,
  tau = 30, by_arm = TRUE, beta0 = 0,
  handling_obs = "switch_to_event",
  handling_rerand = "switch_to_event",
  alternative = "greater"
)
print(a2_naive)
rbci(a2_naive, tech = "quantile")

a3_score <- rtrmst_str(
  time = time, event = event, trt = trt, covdf = covdf,
  rand = "minimization", p = 0.7, m = 100, test = "score",
  rform = ~ c1 + c2 + c3,
  handling_obs = "extend_to_tau",
  tau = 20,
  beta0 = 0.5
)
a3_score
rbci(a3_score) ##これ時間かかりすぎる###############################

# rtrmst_str: Wald statistic with equal stratum weights
a3_wald <- rtrmst_str(
  time = time, event = event, trt0 = trt0, covdf = covdf,
  rand = "permutation", m = 100, test = "wald",
  rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  weight = "equal", tau = 20, beta0 = 0,
  alternative = "two_sided"
)
print(a3_wald)
rbci(a3_wald, tech = "bisection", range = c(-10, 10), tol = 0.001)

# rtrmst_str: unstandardized statistic with Mantel-Haenszel weights
a3_naive <- rtrmst_str(
  time = time, event = event, trt0 = trt0, covdf = covdf,
  rand = "strblock", bsize = 2, m = 100, test = "naive",
  rform = ~ c1 + c2 + c3, weight = "mh",
  handling_obs = "switch_to_event",
  handling_rerand = "switch_to_event",
  tau = 20, beta0 = 0, alternative = "less"
)
print(a3_naive)
rbci(a3_naive, tech = "quantile", conf_level = 0.90)


data("ex_surv")
covdf <- ex_surv[, c("c1", "c2", "c3")]
# 型を意図的にばらす
covdf$c1 <- factor(covdf$c1)
covdf$c2 <- as.character(covdf$c2)
covdf$c3 <- as.integer(covdf$c3)
trt <- ex_surv$trt
str(covdf)
str(trt)

fit <- rtrmst_str(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = trt,
  covdf = covdf,
  rand = "minimization",
  p = 0.7,
  bsize = 2,
  m = 100,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  alternative = "less",
  tau = 10
)

print(fit)

set.seed(123)
sbrand(~ c1 + c2 + c3,
       data = covdf,
       narm = 2,
       bsize = 2)


##
# Generate binary time
##

set.seed(12345)
n <- 50

c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
covdf <- data.frame(c1, c2, c3)
trt0 <- sbrand(~ c1 + c2 + c3, data = covdf, ntrt = 2, bsize = 2)$trt

# Generate binary time
h0 <- 0.3
beta0 <- 0.1
r <- 0.1
p <- h0 + beta0 * trt0 + r * c1 + r * c2 + r * c3
time <- rbinom(n = n, size = 1, prob = p)

df <- data.frame(trt0, c1, c2, c3, time)
mean(time)


a4_wald <- rtrisk(
  response = time, trt0 = trt0, covdf = covdf, rand = "strblock",
  rform = ~ c1 + c2 + c3, family = "poisson", beta0 = 0.1, bsize = 2,
  alternative = "greater", m = 100, test = "wald"
)
print(a4_wald)

a4_score <- rtrisk(
  response = time, trt0 = trt0, covdf = covdf,
  rand = "minimization", p = 0.7,
  rform = ~ c1 + c2 + c3, cform = ~ c1 + c2,
  family = "poisson", beta0 = 0, alternative = "two_sided",
  m = 100, test = "score"
)
print(a4_score)

a5 <- rtrisk(
  response = time, trt0 = trt0, covdf = covdf, rand = "strblock",
  rform = ~ c1 + c2 + c3, family = "gaussian", beta0 = 0, bsize = 2,
  alternative = "greater", m = 100, test = "score"
)
a5

# rtrisk: unstandardized log-odds-ratio statistic
a6 <- rtrisk(
  response = time, trt0 = trt0, covdf = covdf,
  rand = "permutation",
  rform = ~ c1 + c2 + c3, family = "binomial", beta0 = 0,
  alternative = "less", m = 100, test = "naive"
)
print(a6)

# randomization-based confidence intervals for rtrisk
ci4_grid <- rbci(
  a4, tech = "grid", range = c(-2, 2), ngrid = 101,
  conf_level = 0.95
)
ci4_grid

ci4_bisection <- rbci(
  a4, tech = "bisection", range = c(-2, 2), tol = 0.001,
  conf_level = 0.95
)
ci4_bisection

ci4_quantile <- rbci(
  a4, tech = "quantile", conf_level = 0.90
)
ci4_quantile



# 単調性のプロット
source("dev/checkmonos.R")

out_score_cox <- checkmonos(
  time = time,
  event = event,
  trt0 = trt0,
  covdf = covdf,
  rform = ~ c1 + c2,
  cform = ~ c1 + c2,
  method = "cox",
  margins = seq(-20, 20, by = 1),
  m = 2000,
  rand = "minimization",
  p = 0.7,
  seed = 123
)

out_score_cox$summary
out_score_cox$reference_zscore

out_score_rmst <- checkmonos(
  time = time,
  event = event,
  trt0 = trt0,
  covdf = covdf,
  rform = ~ c1 + c2,
  cform = ~ c1 + c2,
  method = "ipcw",
  tau = 30,
  margins = seq(-20, 20, by = 1),
  m = 2000,
  rand = "minimization",
  p = 0.7,
  seed = 123
)

out_score_rmst$summary
out_score_rmst$reference_zscore




devtools::load_all()
source("dev/checkmonow.R")

out_wald <- checkmonow(
  time = time,
  event = event,
  trt0 = trt0,
  covdf = covdf,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  margins = seq(-20, 20, by = 1),
  m = 100,
  rand = "simple",
  seed = 123,
  plot = TRUE
)

out_wald$summary
out_wald$reference_zscore
out_wald$null_fits


source("dev/checkmonow_rmst.R")

out_wald_rmst <- checkmonow_rmst(
  time = time,
  event = event,
  trt0 = trt0,
  covdf = covdf,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  tau = 30,
  margins = seq(-20, 20, by = 1),
  m = 2000,
  rand = "simple",
  seed = 123,
  plot = TRUE
)

out_wald_rmst$summary
out_wald_rmst$reference_zscore
out_wald_rmst$null_fits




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


#######
as.numeric(strata(covmat))

# survival plots
library(survival)
library(survminer)
event <- c(1, 1, 1, 0)
time <- c(1, 2, 3, 4)
trt0 <- c(1, 1, 0, 0)
df <- data.frame(time, event, trt0)
ggsurvplot(survfit(Surv(time, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")
event <- c(1, 0, 1, 1)
df <- data.frame(time, event, trt0)
ggsurvplot(survfit(Surv(time, event)~trt0, data=df),
           title= "", xlab="", ylab="", censor=TRUE,
           legend.title = "", legend=c(.8,.8), palette = "nejm")
event <- c(1, 0, 1, 0)
df <- data.frame(time, event, trt0)
ggsurvplot(survfit(Surv(time, event)~trt0, data=df),
           title="", xlab="", ylab="", censor=TRUE,
           legend.title = "",
           legend=c(.8,.8), palette = "nejm")


#############

c1 <- factor(c("A", "B", "C", "A", "B", "C"))
c2 <- factor(c("X", "X", "Y", "Y", "X", "Y"))

data <- data.frame(c1, c2)
mf <- model.frame(~ c1 + c2, data = data)
model.matrix(terms(mf), mf)[, -1]

