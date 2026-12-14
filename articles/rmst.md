# RMST analysis

This vignette describes restricted mean survival time (RMST) analysis
using
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md)
and
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
including estimation, handling of non-estimable RMSTs, and
randomization-based inference.

## RMST and its estimation

For each treatment group (a=0,1), the RMST is defined as the mean
survival time restricted to a pre-specified time point `tau`:

\mu_a(\tau)=E\left\[\min(T,\tau)\mid
A=a\right\]=\int_0^{\tau}S_a(t)\\dt, \tag{1}

where T is the event time, A is the treatment group, and S_a is the
survival function in group a. The treatment effect on RMST is defined as

\beta=g\\\mu_1(\tau)\\-g\\\mu_0(\tau)\\,

where g is the identity function for the difference in RMST (dRMST) and
the logarithm function for the log ratio of RMSTs (log-rRMST).

### KM integration

When `method = "km"` in
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
the RMST in each treatment group is estimated by replacing the survival
function in (1) with the Kaplan–Meier (KM) estimator. The variance is
estimated by the Greenwood-type formula ([Collett,
2023](#ref-collett2023)).

### IPCW regression

Inverse probability of censoring weighting (IPCW) regression ([Tian et
al., 2014](#ref-tian2014)) allows covariate adjustment.
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md)
uses only IPCW regression, with an identity link for the dRMST and a log
link for the log-rRMST.
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
also uses IPCW regression with an identity link within each stratum when
`method = "ipcw"` (default). The variance is estimated by the robust
sandwich estimator.

## Pooled RMST analysis

Pooled RMST analysis can be performed using
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
which supports only the dRMST.

### Pooled RMST estimation

In
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
strata are defined by the observed combinations of the variables
specified in `sform`. Within each stratum, the dRMST is estimated using
the method specified by `method`, and the stratum-specific estimates are
combined using a user-specified weighting method.

For stratum s=1,\ldots,S, let \widehat\beta_s denote the dRMST estimated
within the stratum.
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
combines the stratum-specific estimates as

\widehat\beta = \frac{ \sum\_{s=1}^S w_s\widehat\beta_s }{ \sum\_{s=1}^S
w_s },

with estimated variance

\widehat{\mathrm{Var}} \left( \widehat\beta \right) = \frac{
\sum\_{s=1}^S w_s^2 \widehat{\mathrm{Var}} \left( \widehat\beta_s
\right) }{ \left( \sum\_{s=1}^S w_s \right)^2 }.

Four weighting methods are available through the `weight` argument:

- `weight = "n"`: w_s=n_s ([Tian et al., 2019](#ref-tian2019));
- `weight = "invvar"`: w_s=1/\widehat{\mathrm{Var}}(\widehat\beta_s);
- `weight = "equal"`: w_s=1/S;
- `weight = "mh"`: w_s=n\_{1s}n\_{0s}/n_s.

Here, n_s=n\_{1s}+n\_{0s} is the number of participants in stratum s,
and n\_{1s} and n\_{0s} are the numbers assigned to treatment groups 1
and 0, respectively.

With `weight = "invvar"`, strata with a zero variance estimate, such as
strata with no events before \tau, are excluded from the pooled
calculation (i.e., their weights are set to zero), for both the observed
dataset and the randomization distribution.

### Randomization tests and confidence intervals

Randomization tests and confidence intervals follow the procedures
described in [Getting started with
randinfer](https://rkimura1.github.io/randinfer/articles/randinfer.md).

[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
supports `test = "naive"` and `test = "wald"`. The test statistics are
constructed from the pooled estimator \widehat\beta, and the Wald
statistic additionally uses its estimated variance.

Randomization-based confidence intervals can be constructed using
[`rbci()`](https://rkimura1.github.io/randinfer/reference/rbci.md).

## Practical considerations

### RMST estimability

For
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md)
and
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
the estimability of RMST depends on the relationship between \tau and
the largest observed time, the censoring pattern, and the estimation
method. To characterize these situations, the following five cases are
distinguished for each treatment arm (within each stratum for
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)).

| Case | Description | Estimable (IPCW regression) | Estimable (KM integration) |
|:--:|:---|:--:|:--:|
| 0 | The largest observed time is greater than or equal to \tau. | Yes | Yes |
| 1 | The largest observed time is censored before \tau, with at least one event. | Yes | No |
| 2 | All observations are censored before \tau. | No | No |
| 3 | The largest observed time is an event before \tau. | Yes | Yes |
| 4 | No observations in the arm. | No | No |

RMST can be made estimable by specifying one of the *tail-handling*
methods described in the next section, in case 1 for KM integration and
in case 2 for both IPCW regression and KM integration.

When the RMST of an arm cannot be estimated, even after the specified
tail handling,
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md)
and
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
handle it differently:

- [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md):
  an error is returned, in both the observed dataset and the
  randomization distribution.
- [`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md):
  - In the observed dataset, an error is returned, except for case 4, in
    which the stratum is excluded from the pooled calculation.
  - In the randomization distribution, the stratum is excluded from the
    pooled calculation (i.e., its weight is set to zero).

### Tail handling

To address potential non-estimability of RMST, two tail-handling methods
adapted from Horiguchi & Uno ([2020](#ref-horiguchi2020)) are available:

- `"extend_to_tau"` extends the last censored observation to \tau;
- `"switch_to_event"` changes the last censored observation to an event.

For both IPCW regression and KM integration, tail handling can be
applied to case 1 as well as case 2.

Even when cases 1 and 2 do not occur in the observed dataset, they may
occur when constructing the randomization distribution. Thus, the
`tail_obs` and `tail_rerand` arguments specify the tail-handling methods
for the observed dataset and for constructing the randomization
distribution, respectively. By default, both `tail_obs` and
`tail_rerand` are set to `"none"`, leaving the data unchanged unless
tail handling is explicitly specified.

A single rule can be specified for both case 1 and case 2, or separate
rules can be specified using a named vector, for example:

``` r

tail_obs = c(case1 = "none", case2 = "extend_to_tau")
tail_rerand = c(case1 = "none", case2 = "switch_to_event")
```

## Examples

The following examples use the same `ex_surv` dataset as in [Getting
started with
randinfer](https://rkimura1.github.io/randinfer/articles/randinfer.html#survival-outcome).
The RMST functions follow the same general workflow as the other
randomization test functions, with RMST-specific arguments explained
where relevant.

``` r

library(randinfer)

data(ex_surv)
covdf <- ex_surv[, c("c1", "c2", "c3")]
```

For faster vignette building, the examples below use `m = 100` (the
default is `m = 10000`).

### RMST difference

The following example performs a randomization test for IPCW-based
dRMST.

``` r

# Randomization test for IPCW-based dRMST
set.seed(123)
fit_rmst <- rtrmst(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  tau = 24,
  effect = "dRMST",
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  rand = "minimization",
  p = 0.7,
  m = 100
)
print(fit_rmst)
#>  effect     estimate    z.score    p.value
#>  dRMST         2.697      1.671      0.060
#> 
#> Method: Score-based randomization test (robust SE) 
#>  Alternative hypothesis: dRMST ≠ 0 
#>  Complete cases: 100
#>  Analysis method: IPCW adjustment
#>  Truncation time (tau): 24 
#>  Analysis formula: ~trt + c1 + c2 + c3 
#>  Re-randomizations: 100 
#>  Randomization: Minimization (p = 0.7) 
#>  Randomization adjustment factors: ~c1 + c2 + c3 
#>  RMST tail handling for each arm:
#>   Observed dataset: none 
#>   Randomization distribution: none

# Randomization-based confidence interval
rbci(
  fit_rmst,
  range = c(-10, 10),
  conf_level = 0.95
)
#>  effect     estimate   lower.CL   upper.CL
#>  dRMST         2.697     -0.040      6.960
#> 
#> Method: Score-based RBCI (robust SE) 
#>  Technique: Grid search 
#>  Confidence level: 0.95
#>  Grid points: 501
#>  Search range: [-10, 10]
```

The following toy example illustrates how tail handling prevents the
randomization test from failing when case 2 occurs under
re-randomization.

``` r

# Toy dataset
toy <- data.frame(
  time = c(2, 12, 4, 6, 3, 13, 5, 7),
  event = c(1, 0, 0, 0, 1, 0, 0, 0),
  trt = c(0, 0, 0, 0, 1, 1, 1, 1)
)

# Randomization test with tail handling
set.seed(123)
fit_tail <- rtrmst(
  time = toy$time,
  event = toy$event,
  trt = toy$trt,
  covdf = toy,
  tau = 10,
  rform = ~ 1,
  cform = ~ 1,
  rand = "permutation",
  test = "wald",
  m = 100,
  tail_rerand = c(case1 = "none", case2 = "extend_to_tau")
)
print(fit_tail)
#>  effect     estimate     z.wald    p.value
#>  dRMST         0.250      0.103      0.980
#> 
#> Method: Wald-based randomization test (robust SE) 
#>  Alternative hypothesis: dRMST ≠ 0 
#>  Complete cases: 8
#>  Analysis method: IPCW adjustment
#>  Truncation time (tau): 10 
#>  Analysis formula: ~trt 
#>  Re-randomizations: 100 
#>  Randomization: Permutation 
#>  RMST tail handling for each arm:
#>   Observed dataset: none 
#>   Randomization distribution:
#>    Case 1: none 
#>    Case 2: extend_to_tau
```

Here, `tail_rerand` applies `"extend_to_tau"` when case 2 occurs in the
randomization distribution, while leaving case 1 unchanged.

### Pooled RMST difference

In the following examples, `sform = ~ c1 + c2` defines the strata by the
observed combinations of `c1` and `c2`. The stratum-specific estimates
are pooled with weights based on stratum size (`weight = "n"`). In the
printed stratum-specific results, `weight` denotes w_s/\sum_s w_s.

The following example performs the pooled RMST analysis with
`method = "ipcw"`:

``` r

# Randomization test for pooled dRMST (IPCW regression)
set.seed(123)
fit_pooled <- rtrmst_str(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  tau = 12,
  rform = ~ c1 + c2 + c3,
  sform = ~ c1 + c2,
  method = "ipcw",
  weight = "n",
  rand = "minimization",
  p = 0.7,
  m = 100,
  test = "wald"
)
print(fit_pooled)
#>  effect           estimate     z.wald    p.value
#>  pooled dRMST        1.087      1.402      0.160
#>  By stratum:
#>  c1 c2  n weight estimate  case
#>   0  0 26  0.260    0.626 (0,0)
#>   0  1 22  0.220    1.197 (0,0)
#>   1  0 28  0.280    3.327 (0,0)
#>   1  1 24  0.240   -1.128 (0,0)
#>  Case (arm 0, arm 1):
#>   0 = the largest observed time is greater than or equal to tau
#>   1 = the largest observed time is censored before tau, with at least one event
#>   2 = all observations are censored before tau
#>   3 = the largest observed time is an event before tau
#>   4 = no observations in the arm
#> 
#> Method: Wald-based randomization test (robust SE) 
#>  Alternative hypothesis: pooled dRMST ≠ 0 
#>  Complete cases: 100
#>  Analysis method: Stratified pooled dRMST
#>  Estimation method: IPCW regression
#>  Truncation time (tau): 12
#>  Weighting method: Stratum size 
#>  Stratification factors: ~c1 + c2 
#>  Re-randomizations: 100 
#>  Randomization: Minimization (p = 0.7) 
#>  Randomization adjustment factors: ~c1 + c2 + c3 
#>  RMST tail handling for each arm:
#>   Observed dataset: none 
#>   Randomization distribution: none

# Randomization-based confidence interval
rbci(
  fit_pooled,
  range = c(-10, 10),
  conf_level = 0.95
)
#>  effect           estimate   lower.CL   upper.CL
#>  pooled dRMST        1.087     -0.640      2.640
#> 
#> Method: Wald-based RBCI (robust SE) 
#>  Technique: Grid search 
#>  Confidence level: 0.95
#>  Grid points: 501
#>  Search range: [-10, 10]
```

The pooled RMST analysis can also be performed with `method = "km"`:

``` r

# Randomization test for pooled dRMST (KM integration)
set.seed(123)
fit_pooled_km <- rtrmst_str(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  tau = 12,
  rform = ~ c1 + c2 + c3,
  sform = ~ c1 + c2,
  method = "km",
  weight = "n",
  rand = "minimization",
  p = 0.7,
  m = 100,
  test = "wald"
)
#> Warning: At least one stratum was excluded in 1% of the randomization distribution.
#> ℹ See `fit_by_stratum` in the returned object for details.
print(fit_pooled_km)
#>  effect           estimate     z.wald    p.value
#>  pooled dRMST        1.087      1.404      0.160
#>  By stratum:
#>  c1 c2  n weight estimate  case
#>   0  0 26  0.260    0.626 (0,0)
#>   0  1 22  0.220    1.197 (0,0)
#>   1  0 28  0.280    3.327 (0,0)
#>   1  1 24  0.240   -1.128 (0,0)
#>  Case (arm 0, arm 1):
#>   0 = the largest observed time is greater than or equal to tau
#>   1 = the largest observed time is censored before tau, with at least one event
#>   2 = all observations are censored before tau
#>   3 = the largest observed time is an event before tau
#>   4 = no observations in the arm
#> 
#> Method: Wald-based randomization test (Greenwood SE) 
#>  Alternative hypothesis: pooled dRMST ≠ 0 
#>  Complete cases: 100
#>  Analysis method: Stratified pooled dRMST
#>  Estimation method: Kaplan-Meier integration
#>  Truncation time (tau): 12
#>  Weighting method: Stratum size 
#>  Stratification factors: ~c1 + c2 
#>  Re-randomizations: 100 
#>  Randomization: Minimization (p = 0.7) 
#>  Randomization adjustment factors: ~c1 + c2 + c3 
#>  RMST tail handling for each arm:
#>   Observed dataset: none 
#>   Randomization distribution: none

# Randomization-based confidence interval
rbci(
  fit_pooled_km,
  range = c(-10, 10),
  conf_level = 0.95
)
#>  effect           estimate   lower.CL   upper.CL
#>  pooled dRMST        1.087     -0.640      2.640
#> 
#> Method: Wald-based RBCI (Greenwood SE) 
#>  Technique: Grid search 
#>  Confidence level: 0.95
#>  Grid points: 501
#>  Search range: [-10, 10]
```

## References

Collett, D. (2023). *Modelling survival data in medical research* (4th
ed.). Chapman & Hall/CRC.

Horiguchi, M., & Uno, H. (2020). On permutation tests for comparing
restricted mean survival time with small sample from randomized trials.
*Statistics in Medicine*, *39*(20), 2655–2670.
<https://doi.org/10.1002/sim.8565>

Tian, L., Jiang, F., Hasegawa, T., Uno, H., Pfeffer, M., & Wei, L. J.
(2019). Moving beyond the conventional stratified analysis to estimate
an overall treatment efficacy with the data from a comparative
randomized clinical study. *Statistics in Medicine*, *38*(6), 917–932.
<https://doi.org/10.1002/sim.8015>

Tian, L., Zhao, L., & Wei, L. J. (2014). Predicting the restricted mean
event time with the subject’s baseline covariates in survival analysis.
*Biostatistics*, *15*(2), 222–233.
<https://doi.org/10.1093/biostatistics/kxt050>
