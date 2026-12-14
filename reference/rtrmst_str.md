# Randomization test for pooled difference in restricted mean survival time (dRMST)

This function performs randomization tests for the pooled dRMST across
strata in randomized controlled trials. Stratum-specific dRMSTs are
estimated by IPCW regression or by direct integration of the
Kaplan–Meier curve, and combined using the specified weighting method.

## Usage

``` r
rtrmst_str(
  time,
  event,
  trt,
  covdf,
  tau,
  rform = NULL,
  sform,
  method = c("ipcw", "km"),
  weight = c("n", "invvar", "equal", "mh"),
  rand = c("simple", "permutation", "strblock", "minimization"),
  p = NULL,
  maxdiff = NULL,
  pmaxdiff = NULL,
  bsize = NULL,
  m = 10000,
  test = c("wald", "naive"),
  beta0 = 0,
  alternative = c("two_sided", "greater", "less"),
  tail_obs = c("none", "extend_to_tau", "switch_to_event"),
  tail_rerand = c("none", "extend_to_tau", "switch_to_event"),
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

- rform:

  A formula specifying the randomization adjustment factors (e.g.,
  `~ c1 + c2`). This argument is not used for `rand = "simple"` or
  `"permutation"` and defaults to `NULL`. For `rand = "strblock"`, `~ 1`
  specifies unstratified permuted block randomization, whereas `NULL` is
  not allowed. For `rand = "minimization"`, at least one factor is
  required; neither `NULL` nor `~ 1` is allowed. Interaction terms are
  not supported.

- sform:

  A formula specifying the variables used to define strata for the
  stratified analysis. Strata are formed by combinations of the
  variables specified in `sform` (e.g., `~ c1 + c2`). Interaction terms
  and `~ 1` are not supported.

- method:

  A character string specifying the method used to estimate the
  stratum-specific dRMST. Options include:

  - `"ipcw"`: IPCW regression with an identity link based on Tian et al.
    (2014), with the censoring distribution estimated separately within
    each treatment arm (default).

  - `"km"`: direct integration of the Kaplan–Meier estimator from 0 to
    `tau` in each treatment arm, with the Greenwood-type variance
    estimator.

- weight:

  A character string specifying the weighting method used to combine
  stratum-specific dRMST estimates. Options include:

  - `"n"`: stratum-size weights (default; Tian et al., 2019).

  - `"invvar"`: inverse-variance weights.

  - `"equal"`: equal weights.

  - `"mh"`: weights proportional to \\n\_{1s} n\_{0s} / n_s\\, analogous
    to the weighting used in Mantel-Haenszel-type stratified analyses.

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

  A character string specifying the test statistic: `"wald"` (default)
  or `"naive"`. See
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

  Tail-handling rules for the observed dataset (default is `"none"`).
  See
  [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md)
  for the available rules.

- tail_rerand:

  Tail-handling rules for the randomization distribution (default is
  `"none"`). See
  [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md)
  for the available rules.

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

An object of class `rtrmst_str` containing the observed analysis
results, randomization test results, stratum-specific results
(`fit_by_stratum`), analysis configuration, and input data. For each
re-randomization, `fit_by_stratum` records the stratum weights
(`ws_rdist`), the numbers of participants in excluded strata
(`nlos_rdist`), and the cases (`case_rdist`).

## Details

The following five cases are distinguished for each treatment arm within
each stratum, based on the relationship between `tau` and the largest
observed time, as well as the censoring pattern:

- Case 0: the largest observed time is greater than or equal to `tau`.

- Case 1: the largest observed time is censored before `tau`, with at
  least one event.

- Case 2: all observations are censored before `tau`.

- Case 3: the largest observed time is an event before `tau`.

- Case 4: no observations in the arm.

Data modifications specified by `tail_obs` and `tail_rerand` are
performed only for cases 1 and 2.

For the observed dataset, case 2 without tail handling results in an
error, whereas strata with case 4 are excluded from the pooled
calculation. When constructing the randomization distribution, strata
with case 2 without tail handling or case 4 are excluded from the pooled
calculation. With `weight = "invvar"`, strata with a zero variance
estimate are also excluded, for both the observed dataset and the
randomization distribution. The corresponding stratum weights are set to
zero. For `method = "km"`, case 1 without tail handling is treated in
the same way as case 2.

## Missing data

Missing values are not allowed in `trt`, `trtmat`, or randomization
adjustment factors used to generate treatment assignments internally.
Participants with missing outcomes (`response`, or either `time` or
`event`) or analysis variables specified by `cform` (`sform` for
`rtrmst_str()`) are excluded from the calculation of test statistics.

Treatment assignments used to construct the randomization distribution
are generated for all participants, including those excluded from the
analysis. Test statistics are then calculated using only complete cases.
If `trtmat` is supplied, it must include all participants.

## References

Tian L, Zhao L, and Wei LJ (2014). Predicting the restricted mean event
time with the subject's baseline covariates in survival analysis.
*Biostatistics.* **15**(2): 222-233.
[doi:10.1093/biostatistics/kxt050](https://doi.org/10.1093/biostatistics/kxt050)

Tian L, Jiang F, Hasegawa T, Uno H, Pfeffer M, and Wei LJ (2019). Moving
beyond the conventional stratified analysis to estimate an overall
treatment efficacy with the data from a comparative randomized clinical
study. *Statistics in Medicine.* **38**(6): 917-932.
[doi:10.1002/sim.8015](https://doi.org/10.1002/sim.8015)

## Examples

``` r
data(ex_surv)
covdf <- ex_surv[, c("c1", "c2", "c3")]

# Randomization test for pooled dRMST (IPCW regression).
set.seed(123)
fit_ipcw <- rtrmst_str(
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
print(fit_ipcw)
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

# Randomization test for pooled dRMST (Kaplan--Meier integration).
set.seed(123)
fit_km <- rtrmst_str(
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
print(fit_km)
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
```
