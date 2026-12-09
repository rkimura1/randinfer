# Randomization test for restricted mean survival time (RMST)

This function performs randomization tests for the difference or ratio
of RMSTs in randomized controlled trials. The RMST is estimated using
inverse probability of censoring weighting (IPCW) regression based on
Tian et al. (2014), with optional covariate adjustment.

## Usage

``` r
rtrmst(
  time,
  event,
  trt,
  covdf,
  tau,
  effect = c("dRMST", "log-rRMST"),
  rform = NULL,
  cform,
  rand = c("simple", "permutation", "strblock", "minimization"),
  p = NULL,
  maxdiff = NULL,
  pmaxdiff = NULL,
  bsize = NULL,
  m = 10000,
  test = c("score", "wald", "naive"),
  beta0 = 0,
  alternative = c("two_sided", "greater", "less"),
  tail_obs = c("none", "extend_to_tau", "switch_to_event"),
  tail_rerand = c("none", "extend_to_tau", "switch_to_event"),
  by_arm = TRUE,
  timefix = TRUE,
  trtmat = NULL,
  cores = 1
)
```

## Arguments

- time:

  A numeric vector indicating survival time.

- event:

  A numeric vector indicating event status (`1` = event, `0` =
  censored).

- trt:

  A numeric vector indicating the treatment assignment (`1` = test
  group, `0` = control group).

- covdf:

  A data.frame containing variables used for randomization and/or
  analysis. Randomization adjustment factors specified in `rform` may be
  supplied as a factor, character, integer, or integer-valued numeric
  variable.

- tau:

  A numeric value specifying the truncation time for RMST calculation.

- effect:

  A character string specifying the RMST effect measure. Options
  include:

  - `"dRMST"`: difference in RMSTs (test group minus control group).

  - `"log-rRMST"`: log ratio of RMSTs (test group divided by control
    group).

- rform:

  A formula specifying the randomization adjustment factors (e.g.,
  `~ c1 + c2`). This argument is not used for `rand = "simple"` or
  `"permutation"` and defaults to `NULL`. For `rand = "strblock"`, `~ 1`
  specifies unstratified permuted block randomization, whereas `NULL` is
  not allowed. For `rand = "minimization"`, at least one factor is
  required; neither `NULL` nor `~ 1` is allowed. Interaction terms are
  not supported.

- cform:

  A formula specifying variables used in the regression model (e.g.,
  `~ c1 + c2 + c3`). Use `~ 1` for no covariate adjustment.

- rand:

  A character string specifying the randomization procedure used to
  generate treatment assignments for the randomization distribution.
  Options include: `"simple"` (default), `"permutation"`, `"strblock"`,
  and `"minimization"`.

- p:

  A numeric value in the interval (0, 1\] specifying the allocation
  probability for reducing total imbalance under minimization. This
  argument is used only when `rand = "minimization"`.

- maxdiff:

  An integer specifying the group-size imbalance threshold under
  minimization. If `NULL` (default), group-size imbalance control is not
  applied. This argument is used only when `rand = "minimization"`.

- pmaxdiff:

  A numeric value in the interval (0, 1\], specifying the allocation
  probability used when the group-size imbalance reaches or exceeds
  `maxdiff`. This argument must be specified when `maxdiff` is specified
  and is used only when `rand = "minimization"`.

- bsize:

  A positive integer or a vector of positive integers specifying the
  block size(s). If a vector is provided, the block size for each block
  is randomly chosen from the vector. The actual block size is
  calculated as `2 * bsize`. This argument is used only when
  `rand = "strblock"`.

- m:

  An integer specifying the number of treatment assignments generated to
  construct the randomization distribution (default is `10000`). If
  `trtmat` is passed, `m` is set to `ncol(trtmat)`.

- test:

  A character string specifying the test statistic. Options include
  `"score"` (default), `"wald"`, and `"naive"`. See
  [`vignette("randinfer")`](https://rkimura1.github.io/randinfer/articles/randinfer.md)
  for details.

- beta0:

  A numeric value specifying the null value of the effect measure
  (default is `0`).

- alternative:

  A character string specifying the alternative hypothesis. Options
  include:

  - `"two_sided"`: two-sided test (default).

  - `"greater"`: upper one-sided test.

  - `"less"`: lower one-sided test.

- tail_obs:

  Tail-handling rules for the observed dataset (default is `"none"`). A
  single rule applies to both case 1 and case 2. Alternatively, a named
  vector `c(case1 = ..., case2 = ...)` can specify separate rules. The
  cases are defined separately for each arm:

  - Case 1: the largest observed time in an arm is censored before
    `tau`, with at least one event. RMST estimation using IPCW
    regression is possible without tail handling.

  - Case 2: all observations in an arm are censored before `tau`. RMST
    estimation using IPCW regression is not possible without tail
    handling.

  The handling methods are adapted from Horiguchi and Uno (2020).

  - `"none"`: do not modify the data (an error is returned for case 2).

  - `"extend_to_tau"`: extend the last censored observation to `tau`.

  - `"switch_to_event"`: change the last censored observation to an
    event.

- tail_rerand:

  Tail-handling rules used when constructing the randomization
  distribution (default is `"none"`). The format and available rules are
  the same as for `tail_obs`. If case 2 occurs without tail handling, an
  error is returned.

- by_arm:

  Logical; if `TRUE`, the censoring distribution is estimated separately
  within each treatment arm. If `FALSE`, a common censoring distribution
  is estimated using both treatment arms.

- timefix:

  Logical; if `TRUE`, near ties caused by floating-point roundoff are
  adjusted using
  [`survival::aeqSurv()`](https://rdrr.io/pkg/survival/man/aeqSurv.html)
  before case classification and tail handling. The resulting times are
  used throughout the analysis. Use `FALSE` for continuously generated
  simulation times that should remain distinct.

- trtmat:

  An optional \\n \times m\\ numeric matrix of treatment assignments (0
  or 1), with one row per participant and one column per
  re-randomization. If passed, treatment assignments for the
  randomization distribution are not generated internally, and `m` is
  set to `ncol(trtmat)`.

- cores:

  Number of CPU cores used to compute the `m` test statistics that form
  the randomization distribution. The default is `1`, for which parallel
  computation is not used.

## Value

An object of class `rtrmst` containing the observed analysis results,
randomization test results, analysis configuration, and input data
restricted to complete cases, and a complete-case indicator.

## Missing data

Missing values are not allowed in `trt`, `trtmat`, or randomization
adjustment factors used to generate treatment assignments internally.
Participants with missing outcomes (`response`, or either `time` or
`event`) or analysis variables specified by `cform` (`sform` for
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md))
are excluded from the calculation of test statistics.

Treatment assignments used to construct the randomization distribution
are generated for all participants, including those excluded from the
analysis. Test statistics are then calculated using only complete cases.
If `trtmat` is supplied, it must include all participants.

## References

Tian L, Zhao L, and Wei LJ (2014). Predicting the restricted mean event
time with the subject's baseline covariates in survival analysis.
*Biostatistics.* **15**(2): 222-233.
[doi:10.1093/biostatistics/kxt050](https://doi.org/10.1093/biostatistics/kxt050)

Horiguchi M and Uno H (2020). On permutation tests for comparing
restricted mean survival time with small sample from randomized trials.
*Statistics in Medicine.* **39**(20): 2655-2670.
[doi:10.1002/sim.8565](https://doi.org/10.1002/sim.8565)

## Examples

``` r
data(ex_surv)
covdf <- ex_surv[, c("c1", "c2", "c3")]

# Randomization test for IPCW-based dRMST.
set.seed(123)
fit <- rtrmst(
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
print(fit)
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
```
