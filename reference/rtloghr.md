# Randomization test for log hazard ratio (log-HR)

This function performs randomization tests for the log-HR in randomized
controlled trials. The log-HR is estimated using a Cox model, with
optional covariate adjustment and stratification.

## Usage

``` r
rtloghr(
  time,
  event,
  trt,
  covdf,
  rform = NULL,
  cform,
  ties = c("efron", "breslow"),
  rand = c("simple", "permutation", "strblock", "minimization"),
  p = NULL,
  maxdiff = NULL,
  pmaxdiff = NULL,
  bsize = NULL,
  m = 10000,
  test = c("score", "wald", "naive"),
  se_type = c("robust", "model"),
  beta0 = 0,
  alternative = c("two_sided", "greater", "less"),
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

- rform:

  A formula specifying the randomization adjustment factors (e.g.,
  `~ c1 + c2`). This argument is not used for `rand = "simple"` or
  `"permutation"` and defaults to `NULL`. For `rand = "strblock"`, `~ 1`
  specifies unstratified permuted block randomization, whereas `NULL` is
  not allowed. For `rand = "minimization"`, at least one factor is
  required; neither `NULL` nor `~ 1` is allowed. Interaction terms are
  not supported.

- cform:

  A formula specifying variables used in the Cox model, excluding
  treatment. Specify covariates and `strata()` terms as in
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
  (e.g., `~ c3 + strata(c1, c2)`). Use `~ 1` for neither covariate
  adjustment nor stratification.

- ties:

  A character string specifying the method for handling tied event
  times, passed to
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).
  Options are `"efron"` (default) and `"breslow"`.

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

- se_type:

  A character string specifying the type of standard error used for the
  Wald and score statistics: `"robust"` (sandwich; default) or `"model"`
  (model-based). Ignored for `test = "naive"`. See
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

- timefix:

  A logical value indicating whether to correct for near ties in
  survival times due to floating-point rounding errors in
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).
  Defaults to `TRUE`.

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

An object of class `rtloghr` containing the observed analysis results,
randomization test results, analysis configuration, and input data.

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

## Examples

``` r
data(ex_surv)
covdf <- ex_surv[, c("c1", "c2", "c3")]

# Randomization test for log-HR.
set.seed(123)
fit <- rtloghr(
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
print(fit)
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
