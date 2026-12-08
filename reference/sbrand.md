# Generate Treatment Assignment Based on Stratified Permuted Block Randomization

This function generates treatment assignments using stratified permuted
block randomization.

## Usage

``` r
sbrand(formula, data, bsize, narm)
```

## Arguments

- formula:

  A formula specifying the categorical variables used as randomization
  adjustment factors (e.g., `~ c1 + c2 + c3`). Use `~ 1` for
  unstratified permuted block randomization. Interaction terms are not
  supported.

- data:

  A data.frame containing the randomization adjustment factors. Each
  factor may be supplied as a factor, character, integer, or
  integer-valued numeric variable. Continuous numeric variables are not
  allowed.

- bsize:

  A positive integer or a vector of positive integers specifying the
  block size(s). If a vector is provided, the block size for each block
  is randomly chosen from the vector. The actual block size is
  calculated as `narm * bsize`.

- narm:

  An integer of at least 2 specifying the number of treatment arms.

## Value

A list containing the treatment assignments (`trt`), block sizes
(`bsize`), stratum indicators (`stratum`), and the variables in `data`.

## Examples

``` r
set.seed(123)
n <- 100
c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))

result <- sbrand(
  ~ c1 + c2 + c3,
  data = data.frame(c1, c2, c3),
  bsize = c(2, 3),
  narm = 2
)

result$trt
#>   [1] 0 1 0 0 1 1 0 0 1 1 1 0 1 1 1 1 1 1 0 0 0 1 1 0 0 0 1 0 0 0 0 1 1 0 1 0 0
#>  [38] 0 0 1 1 0 1 0 1 0 1 1 0 0 0 0 1 1 1 1 0 1 0 0 0 1 1 0 0 0 1 1 1 0 0 1 0 1
#>  [75] 0 1 0 1 1 0 1 1 0 0 0 1 0 1 1 1 1 0 0 0 0 1 1 1 0 1
head(as.data.frame(result), 10)
#>    trt bsize stratum c1 c2 c3
#> 1    0     6       4  1  1  0
#> 2    1     6       7  0  1  1
#> 3    0     6       4  1  1  0
#> 4    0     4       1  0  0  0
#> 5    1     4       3  0  1  0
#> 6    1     4       6  1  0  1
#> 7    0     6       2  1  0  0
#> 8    0     4       3  0  1  0
#> 9    1     6       4  1  1  0
#> 10   1     6       4  1  1  0
table(result$stratum, result$trt)
#>    
#>      0  1
#>   1  5  5
#>   2  5  5
#>   3  7  8
#>   4 16 15
#>   5  1  0
#>   6  4  4
#>   7  3  4
#>   8  9  9
```
