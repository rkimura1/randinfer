# Randomization test for binary outcomes

This function performs randomization tests for binary outcomes in
randomized controlled trials. It supports the risk difference, log risk
ratio, and log odds ratio. The effect measures are estimated using
generalized linear models with identity, log, and logit links,
respectively.

## Usage

``` r
rtrisk(
  response,
  trt,
  covdf,
  rform = NULL,
  cform,
  effect = c("RD", "log-RR", "log-OR"),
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
  trtmat = NULL,
  cores = 1
)
```

## Arguments

- response:

  A numeric vector indicating the binary outcome (`1` = event, `0` = no
  event).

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

  A formula specifying variables used in the regression model (e.g.,
  `~ c1 + c2 + c3`). Use `~ 1` for no covariate adjustment.

- effect:

  A character string specifying the effect measure. Options include:

  - `"RD"`: risk difference.

  - `"log-RR"`: log risk ratio.

  - `"log-OR"`: log odds ratio.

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

An object of class `rtrisk` containing the observed analysis results,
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
data(ex_bin)
covdf <- ex_bin[, c("c1", "c2", "c3")]

# Randomization test for log risk ratio.
set.seed(123)
fit <- rtrisk(
  response = ex_bin$response,
  trt = ex_bin$trt,
  covdf = covdf,
  effect = "log-RR",
  rform = ~ c1 + c2 + c3,
  cform = ~ c1 + c2 + c3,
  rand = "strblock",
  bsize = 2,
  m = 100
)
print(fit)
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
```
