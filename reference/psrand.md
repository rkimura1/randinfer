# Generate Treatment Assignment Based on Minimization

This function generates covariate-adaptive treatment assignment using
the minimization method, following the approach of Pocock and Simon. It
uses biased-coin probabilities to allocate participants to treatment
arms while minimizing the marginal imbalance of the randomization
adjustment factors, measured by the range method.

## Usage

``` r
psrand(formula, data, narm, p, maxdiff = NULL, pmaxdiff = NULL)
```

## Arguments

- formula:

  A formula specifying the covariates used as randomization adjustment
  factors (e.g., `~ c1 + c2 + c3`). At least one factor must be
  specified. Interaction terms are not supported.

- data:

  A data.frame containing the randomization adjustment factors. Each
  factor may be supplied as a factor, character, integer, or
  integer-valued numeric variable. Continuous numeric variables are not
  allowed.

- narm:

  An integer of at least 2 specifying the number of treatment arms.

- p:

  A numeric value in the interval (0, 1\], specifying the probability of
  assigning a participant to the treatment arm that minimizes covariate
  imbalance.

- maxdiff:

  A positive integer specifying the group-size imbalance threshold. If
  the difference between the group with the maximum size and the group
  with the minimum size reaches or exceeds this value, participants will
  be assigned to the group with the minimum size with a probability of
  `pmaxdiff`, and to other groups with a probability of
  `(1.0 - pmaxdiff) / (number of groups - 1.0)`. If `NULL` (default),
  group-size imbalance control is not applied.

- pmaxdiff:

  A numeric value in the interval (0, 1\], specifying the probability
  for `maxdiff`. This argument must be specified when `maxdiff` is
  specified.

## Value

An integer vector of treatment assignments of length equal to the number
of rows in `data`.

## References

Pocock SJ and Simon R (1975). Sequential treatment assignment with
balancing for prognostic factors in the controlled clinical trial.
*Biometrics.* **31**(1): 103-115.
[doi:10.2307/2529712](https://doi.org/10.2307/2529712)

## Examples

``` r
data(ex_surv)
covdf <- ex_surv[, c("c1", "c2", "c3")]

set.seed(123)
trt1 <- psrand(
  ~ c1 + c2 + c3,
  data = covdf,
  narm = 2,
  p = 0.9
)

# Check the balance
table(trt1)
#> trt1
#>  0  1 
#> 50 50 
lapply(covdf, table, trt1)
#> $c1
#>    trt1
#>      0  1
#>   0 24 24
#>   1 26 26
#> 
#> $c2
#>    trt1
#>      0  1
#>   0 27 27
#>   1 23 23
#> 
#> $c3
#>    trt1
#>      0  1
#>   0 19 19
#>   1 31 31
#> 
max(abs(cumsum(2 * trt1 - 1))) # max difference during enrollment
#> [1] 3

# When the difference in group sizes reaches 2,
# the next participant is assigned to the smaller arm with probability 1.
set.seed(123)
trt2 <- psrand(
  ~ c1 + c2 + c3,
  data = covdf,
  narm = 2,
  p = 0.9,
  maxdiff = 2,
  pmaxdiff = 1
)

# Check the balance
table(trt2)
#> trt2
#>  0  1 
#> 50 50 
lapply(covdf, table, trt2)
#> $c1
#>    trt2
#>      0  1
#>   0 24 24
#>   1 26 26
#> 
#> $c2
#>    trt2
#>      0  1
#>   0 27 27
#>   1 23 23
#> 
#> $c3
#>    trt2
#>      0  1
#>   0 19 19
#>   1 31 31
#> 
max(abs(cumsum(2 * trt2 - 1))) # max difference during enrollment
#> [1] 2
```
