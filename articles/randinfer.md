# Getting started with randinfer

`randinfer` is an R package for randomization-based inference in two-arm
randomized controlled trials. It provides randomization tests, including
non-inferiority tests, and constructs randomization-based confidence
intervals.

`randinfer` supports, through the `rand` argument, simple randomization,
permutation of the observed treatment assignments, stratified permuted
block randomization, and Pocock–Simon minimization ([Pocock & Simon,
1975](#ref-pocock1975)); for other procedures, treatment assignments can
be supplied through `trtmat`. Currently, all randomization procedures
except permutation target a 1:1 allocation ratio. See the [Randomization
procedures](https://rkimura1.github.io/randinfer/articles/rand.md)
vignette for details.

The main functions for randomization tests are:

| Function | Effect measure | Estimation method |
|----|----|----|
| [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md) (`effect = "dRMST"`) | dRMST | IPCW regression with an identity link ([Tian et al., 2014](#ref-tian2014)) |
| [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md) (`effect = "log-rRMST"`) | log-rRMST | IPCW regression with a log link ([Tian et al., 2014](#ref-tian2014)) |
| [`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md) | pooled dRMST | IPCW regression or KM integration by stratum |
| [`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md) | log-HR | Cox regression |
| [`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md) (`effect = "RD"`) | RD | linear regression |
| [`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md) (`effect = "log-RR"`) | log-RR | Poisson regression |
| [`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md) (`effect = "log-OR"`) | log-OR | logistic regression |

Abbreviations: dRMST, difference in restricted mean survival time;
log-rRMST, log ratio of restricted mean survival times; IPCW, inverse
probability of censoring weighting; KM, Kaplan–Meier; RD, risk
difference; log-HR, log hazard ratio; log-RR, log risk ratio; log-OR,
log odds ratio.

For
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md),
IPCW weights are based on KM estimates of the censoring distribution,
either by treatment arm (`by_arm = TRUE`, default) or pooled across arms
(`by_arm = FALSE`). Currently,
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
with `method = "ipcw"` estimates the censoring distribution separately
for each stratum and arm.

For RMST-specific considerations, including estimability and tail
handling, see the [RMST
analysis](https://rkimura1.github.io/randinfer/articles/rmst.md)
vignette.

For
[`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
tied event times in Cox regression are handled using the Efron method by
default. The Breslow method can be selected using `ties = "breslow"`.

## Randomization tests

### Test statistics

For
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md),
[`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
and
[`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md),
let \beta denote the regression coefficient for the treatment indicator.
Depending on the function, \beta represents the dRMST or log-rRMST in
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md),
the log-HR in
[`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
and the RD, log-RR, or log-OR in
[`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md).
In addition,
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
supports pooled dRMST analysis. See the [Pooled RMST
analysis](https://rkimura1.github.io/randinfer/articles/rmst.html#pooled-rmst-analysis)
section for details.

Consider the null hypothesis

H_0:\beta=\beta_0.

Let \widehat{\beta} denote the estimate of the treatment effect
parameter under the observed treatment assignment.

Three test statistics are available through the `test` argument:

- `"naive"`: the difference \widehat{\beta} - \beta_0.
- `"wald"`: a Wald statistic.
- `"score"`: a score statistic evaluated under the null hypothesis (not
  available for
  [`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)).

For the Wald and score statistics, variances are estimated using
sandwich variance estimators by default, except for
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md)
with `method = "km"`, which uses the Greenwood-type variance (see [KM
integration](https://rkimura1.github.io/randinfer/articles/rmst.html#km-integration)).
For
[`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md)
and
[`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md),
model-based variances can be used instead by setting
`se_type = "model"`.

The naive and Wald statistics are

T\_{\mathrm{obs}}^{\mathrm{naive}}(\beta_0) = \widehat{\beta}-\beta_0,

and

T\_{\mathrm{obs}}^{\mathrm{wald}}(\beta_0) = \frac{
\widehat{\beta}-\beta_0 }{ \sqrt{ \widehat{\mathrm{Var}} \left(
\widehat{\beta} \right) } }.

For the score statistic, nuisance parameters are estimated under
H_0:\beta=\beta_0, and the score for the treatment parameter is then
evaluated using these nuisance parameter estimates. Let
U\_{\beta,\mathrm{obs}}(\beta_0) denote the resulting score. Then,

T\_{\mathrm{obs}}^{\mathrm{score}}(\beta_0) = \frac{
U\_{\beta,\mathrm{obs}}(\beta_0) }{ \sqrt{ \widehat{\mathrm{Var}} \left(
U\_{\beta,\mathrm{obs}}(\beta_0) \right) } }.

With `se_type = "robust"` (default), the variance of the score is
estimated by a sandwich estimator, which yields the generalized score
statistic ([Boos, 1992](#ref-boos1992)).

### Randomization distribution

The randomization distribution is constructed by repeatedly generating
treatment assignments according to the randomization procedure specified
by `rand` (see [Randomization
procedures](https://rkimura1.github.io/randinfer/articles/rand.md)).
Alternatively, a user-supplied matrix of treatment assignments can be
provided through `trtmat`. The randomization procedure and its
associated settings should correspond to those used to generate the
observed treatment assignment passed through `trt`.

For each of the M assignments, let T_m^\pi denote the corresponding test
statistic selected by `test`, where m=1,\ldots,M. The resulting
randomization distribution is

T_1^\pi,\ldots,T_M^\pi,

with each statistic calculated at \beta_0=0.

### Monte Carlo *p*-values

Let T\_{\mathrm{obs}}(\beta_0) denote the observed test statistic
selected by `test`. Using T\_{\mathrm{obs}}(\beta_0) and the
randomization distribution, `randinfer` calculates the upper-tail and
lower-tail Monte Carlo *p*-values as

\widehat p\_+(\beta_0) = \frac{1}{M} \sum\_{m=1}^{M} \mathbf{1} \left\\
T_m^\pi \ge T\_{\mathrm{obs}}(\beta_0) \right\\,

and

\widehat p\_-(\beta_0) = \frac{1}{M} \sum\_{m=1}^{M} \mathbf{1} \left\\
T_m^\pi \le T\_{\mathrm{obs}}(\beta_0) \right\\.

The two-sided Monte Carlo *p*-value is

\widehat p\_{\pm}(\beta_0) = \min \left\[ 1,\\ 2\min \left\\ \widehat
p\_+(\beta_0), \widehat p\_-(\beta_0) \right\\ \right\].

Accordingly,

- `alternative = "greater"` reports \widehat p\_+(\beta_0);
- `alternative = "less"` reports \widehat p\_-(\beta_0);
- `alternative = "two_sided"` reports \widehat p\_{\pm}(\beta_0).

If any test statistic in the randomization distribution is `NA` or
`NaN`, the randomization test results in an error.

### Missing data

Missing values are not allowed in `trt`, `trtmat`, or randomization
adjustment factors used to generate treatment assignments internally.
Participants with missing outcomes or analysis covariates (variables in
`cform`, or `sform` for
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md))
are excluded from the calculation of test statistics.

However, treatment assignments used to construct the randomization
distribution are generated for all participants supplied to the
function, including those excluded from the analysis, to preserve the
original randomization procedure. If `trtmat` is supplied, it must
include all participants before exclusion.

## Randomization-based confidence intervals

[`rbci()`](https://rkimura1.github.io/randinfer/reference/rbci.md)
constructs randomization-based confidence intervals using the
randomization distribution generated during the randomization test.

Grid search and bisection obtain confidence intervals by numerically
inverting the randomization test over candidate values of \beta_0. The
bisection approach follows Luo et al. ([2021](#ref-luo2021)). The
confidence intervals obtained with `test = "score"` and their
performance under stratified permuted block randomization and
minimization are described in a manuscript in preparation.

For Wald-based inference,
[`rbci()`](https://rkimura1.github.io/randinfer/reference/rbci.md) also
provides a direct construction based on a quantile of the randomization
distribution, following an approach similar to that of Ditzhaus et al.
([2023](#ref-ditzhaus2023)).

Let q\_{1-\alpha}^{\pi} denote the (1-\alpha) quantile of

\left\|T_1^\pi\right\|, \ldots, \left\|T_M^\pi\right\|.

The corresponding confidence interval is

\left\[ \widehat\beta - q\_{1-\alpha}^{\pi} \sqrt{
\widehat{\mathrm{Var}} \left( \widehat\beta \right) }, \quad
\widehat\beta + q\_{1-\alpha}^{\pi} \sqrt{ \widehat{\mathrm{Var}} \left(
\widehat\beta \right) } \right\].

This option is available with `tech = "quantile"` when the randomization
test is performed with `test = "wald"`.

## Examples

``` r

library(randinfer)
library(ggplot2)
library(ggsurvfit)
```

For faster vignette building, the examples below use `m = 100` (the
default is `m = 10000`).

### Survival outcome

In `ex_surv`, the observed treatment assignment was generated using
Pocock–Simon minimization with `c1`, `c2`, and `c3` as randomization
adjustment factors and `p = 0.7`. The randomization distribution is
therefore generated using the same randomization procedure and settings.

``` r

data(ex_surv)
covdf <- ex_surv[, c("c1", "c2", "c3")]
ex_surv$trtl <- factor(ex_surv$trt, labels = c("Treatment 0", "Treatment 1"))

# Kaplan-Meier plot
survfit2(Surv(time, event) ~ trtl, data = ex_surv) |>
  ggsurvfit(linewidth = 1) +
  add_censor_mark(size = 2) +
  xlab("Time") +
  ylab("Survival probability") +
  add_risktable(stats_label = list(n.risk = "No. at risk"),
                risktable_stats = "n.risk", size = 3) +
  scale_ggsurvfit(x_scales = list(breaks = seq(0, 24, by = 3))) +
  coord_cartesian(xlim = c(0, 24)) +
  scale_colour_brewer(palette = "Set1") +
  theme_classic(base_size = 16, base_family = "sans") +
  theme(legend.position = "inside",
        legend.position.inside = c(1, 1),
        legend.justification.inside = c(1, 1),
        legend.title = element_blank(),
        legend.background = element_blank())
```

![Kaplan-Meier plot](randinfer_files/figure-html/unnamed-chunk-3-1.png)

The following example performs a randomization test for log-HR.

``` r

# Randomization test for log-HR
set.seed(123)
fit_hr <- rtloghr(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  rand = "minimization",
  p = 0.7,
  m = 100
)
print(fit_hr)
#>  effect     estimate    z.score    p.value
#>  log-HR       -0.581     -2.561      0.020
#> 
#> Method: Score-based randomization test (robust SE) 
#>  Alternative hypothesis: log-HR ≠ 0 
#>  Complete cases: 100
#>  Analysis method: Cox model 
#>  Analysis formula: ~trt + c1 + c2 + c3 
#>  Re-randomizations: 100 
#>  Randomization: Minimization (p = 0.7) 
#>  Randomization adjustment factors: ~c1 + c2 + c3
```

Here, `rform` specifies the randomization adjustment factors, while
`cform` specifies the covariates included in the regression model in
addition to treatment, which is added automatically. Variables in both
formulas refer to columns in `covdf`. Interaction terms are not
supported in `rform`. The `cform` argument supports covariate
transformations and interaction terms. For
[`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
`cform` can also include `strata()` terms for stratification, as in
[`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html). In
this example, the Cox model includes treatment, `c1`, `c2`, and `c3` as
explanatory variables.

``` r

# Randomization-based confidence interval
rbci(
  fit_hr,
  range = c(-5, 5),
  conf_level = 0.95
)
#>  effect     estimate   lower.CL   upper.CL
#>  log-HR       -0.581     -1.460     -0.100
#> 
#> Method: Score-based RBCI (robust SE) 
#>  Technique: Grid search 
#>  Confidence level: 0.95
#>  Grid points: 501
#>  Search range: [-5, 5]
```

The `range` argument specifies the search interval for grid search and
the initial interval for bisection. The point estimate must lie strictly
within `range`.

The following example performs a non-inferiority test with a margin of
HR = 1.3.

``` r

# Non-inferiority test for log-HR
set.seed(123)
fit_hr_ni <- rtloghr(
  time = ex_surv$time,
  event = ex_surv$event,
  trt = ex_surv$trt,
  covdf = covdf,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  rand = "minimization",
  p = 0.7,
  m = 100,
  beta0 = log(1.3),
  alternative = "less"
)

print(fit_hr_ni)
#>  effect     estimate    z.score    p.value
#>  log-HR       -0.581     -3.685      0.000
#> 
#> Method: Score-based randomization test (robust SE) 
#>  Alternative hypothesis: log-HR < 0.262364 
#>  Complete cases: 100
#>  Analysis method: Cox model 
#>  Analysis formula: ~trt + c1 + c2 + c3 
#>  Re-randomizations: 100 
#>  Randomization: Minimization (p = 0.7) 
#>  Randomization adjustment factors: ~c1 + c2 + c3
```

The corresponding hypotheses are

H_0: \beta \geq \log(1.3) \quad \text{vs.} \quad H_1: \beta \<
\log(1.3).

Here, `beta0 = log(1.3)` specifies the non-inferiority margin, and
`alternative = "less"` specifies the one-sided alternative in the
direction of a smaller log-HR.

### Binary outcome

In `ex_bin`, the observed treatment assignment was generated using
stratified permuted block randomization with `c1`, `c2`, and `c3` as
randomization adjustment factors and `bsize = 2` (actual block size is
4). The randomization distribution is therefore generated using the same
randomization procedure and settings.

The following example performs a randomization test for log risk ratio.

``` r

data(ex_bin)
covdf <- ex_bin[, c("c1", "c2", "c3")]

# Randomization test for log risk ratio
set.seed(123)
fit_rr <- rtrisk(
  response = ex_bin$response,
  trt = ex_bin$trt,
  covdf = covdf,
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  effect = "log-RR",
  rand = "strblock",
  bsize = 2,
  m = 100
)
print(fit_rr)
#>  effect     estimate    z.score    p.value
#>  log-RR        0.175      0.821      0.420
#> 
#> Method: Score-based randomization test (robust SE) 
#>  Alternative hypothesis: log-RR ≠ 0 
#>  Complete cases: 100
#>  Analysis method: Poisson regression 
#>  Analysis formula: ~trt + c1 + c2 + c3 
#>  Re-randomizations: 100 
#>  Randomization: Stratified block (block size = 4) 
#>  Randomization adjustment factors: ~c1 + c2 + c3

# Randomization-based confidence interval
rbci(
  fit_rr,
  range = c(-5, 5),
  conf_level = 0.95
)
#>  effect     estimate   lower.CL   upper.CL
#>  log-RR        0.175     -0.240      0.620
#> 
#> Method: Score-based RBCI (robust SE) 
#>  Technique: Grid search 
#>  Confidence level: 0.95
#>  Grid points: 501
#>  Search range: [-5, 5]
```

## References

Boos, D. D. (1992). On generalized score tests. *The American
Statistician*, *46*(4), 327–333.
<https://doi.org/10.1080/00031305.1992.10475921>

Ditzhaus, M., Yu, M., & Xu, J. (2023). Studentized permutation method
for comparing two restricted mean survival times with small sample from
randomized trials. *Statistics in Medicine*, *42*(13), 2226–2240.
<https://doi.org/10.1002/sim.9720>

Luo, X., Dasgupta, T., Xie, M., & Liu, R. Y. (2021). Leveraging the
Fisher randomization test using confidence distributions: Inference,
combination and fusion learning. *Journal of the Royal Statistical
Society. Series B, Statistical Methodology*, *83*(4), 777–797.
<https://doi.org/10.1111/rssb.12429>

Pocock, S. J., & Simon, R. (1975). Sequential treatment assignment with
balancing for prognostic factors in the controlled clinical trial.
*Biometrics*, *31*(1), 103–115. <https://doi.org/10.2307/2529712>

Tian, L., Zhao, L., & Wei, L. J. (2014). Predicting the restricted mean
event time with the subject’s baseline covariates in survival analysis.
*Biostatistics*, *15*(2), 222–233.
<https://doi.org/10.1093/biostatistics/kxt050>
