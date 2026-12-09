# Randomization-based confidence interval (RBCI)

This function constructs randomization-based confidence intervals by
inverting randomization tests over candidate values (`tech = "grid"` or
`tech = "bisection"`) or, for `test = "wald"`, directly from a quantile
of the studentized randomization distribution (`tech = "quantile"`).
Confidence intervals obtained with `test = "score"` are described in a
manuscript in preparation. The function can be applied to objects
returned by
[`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
[`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md),
[`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
and
[`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md).

## Usage

``` r
rbci(
  data,
  tech = c("grid", "bisection", "quantile"),
  range = NULL,
  ngrid = 501,
  conf_level = 0.95,
  tol = 0.001,
  warn_only = FALSE
)
```

## Arguments

- data:

  An object returned by
  [`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
  [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md),
  [`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
  or
  [`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md).

- tech:

  A character string specifying the method used to construct the
  confidence interval. Options include:

  - `"grid"`: invert the randomization test over a grid of hypothesized
    values (default).

  - `"bisection"`: search for the confidence limits using the bisection
    method, following Luo et al. (2021). This method assumes
    monotonicity of the one-sided p-value functions within the search
    range.

  - `"quantile"`: construct the confidence interval using a quantile of
    the studentized randomization distribution, extending the
    permutation-based RMST confidence interval of Ditzhaus et al. (2023)
    to other effect measures supported by this package. This option is
    available only for Wald-based inference.

- range:

  A numeric vector of length two specifying the lower and upper limits
  of the search range. This argument must be specified for
  `tech = "grid"` and `tech = "bisection"`, and the point estimate must
  lie strictly within `range`.

- ngrid:

  An integer specifying the number of grid points used when
  `tech = "grid"` (default is `501`).

- conf_level:

  A numeric value specifying the confidence level (default is `0.95`).

- tol:

  A positive numeric value specifying the convergence tolerance for the
  bisection method (default is `0.001`).

- warn_only:

  If `TRUE`, warn and return `NA` for confidence limits instead of
  stopping when the search fails. Defaults to `FALSE`. Ignored for
  `tech = "quantile"`.

## Value

An object of class `rbci` containing the point estimate, confidence
limits, confidence level, test, standard error type, search methods, and
information from the confidence interval search. For `tech = "grid"`,
`conf_set` is a list of `lower` and `upper` endpoint pairs, one per run
of consecutive accepted grid points. For other methods, `conf_set` is
`NULL`.

## References

Luo X, Dasgupta T, Xie M, and Liu RY (2021). Leveraging the Fisher
randomization test using confidence distributions: Inference,
combination and fusion learning. *Journal of the Royal Statistical
Society. Series B, Statistical Methodology.* **83**(4): 777-797.
[doi:10.1111/rssb.12429](https://doi.org/10.1111/rssb.12429)

Ditzhaus M, Yu M, and Xu J (2023). Studentized permutation method for
comparing two restricted mean survival times with small sample from
randomized trials. *Statistics in Medicine.* **42**(13): 2226-2240.
[doi:10.1002/sim.9720](https://doi.org/10.1002/sim.9720)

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

# Randomization-based confidence interval
rbci(fit, range = c(-5, 5))
#>  effect     estimate   lower.CL   upper.CL
#>  log-HR       -0.581     -1.460     -0.100
#> 
#> Method: Score-based RBCI (robust SE) 
#>  Technique: Grid search 
#>  Confidence level: 0.95
#>  Grid points: 501
#>  Search range: [-5, 5]
```
