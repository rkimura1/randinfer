# Print methods for randinfer objects

Print methods for objects returned by functions in the `randinfer`
package.

## Usage

``` r
# S3 method for class 'rbci'
print(x, digits = 3, ...)

# S3 method for class 'rtloghr'
print(x, digits = 3, pdigits = 3, ...)

# S3 method for class 'rtrisk'
print(x, digits = 3, pdigits = 3, ...)

# S3 method for class 'rtrmst'
print(x, digits = 3, pdigits = 3, ...)

# S3 method for class 'rtrmst_str'
print(x, digits = 3, pdigits = 3, ...)
```

## Arguments

- x:

  An object returned by
  [`rtloghr()`](https://rkimura1.github.io/randinfer/reference/rtloghr.md),
  [`rtrmst()`](https://rkimura1.github.io/randinfer/reference/rtrmst.md),
  [`rtrmst_str()`](https://rkimura1.github.io/randinfer/reference/rtrmst_str.md),
  [`rtrisk()`](https://rkimura1.github.io/randinfer/reference/rtrisk.md),
  or [`rbci()`](https://rkimura1.github.io/randinfer/reference/rbci.md).

- digits:

  Number of digits after the decimal point used for the estimate, test
  statistic, stratum-specific results, and confidence limits.

- ...:

  Additional arguments, currently unused.

- pdigits:

  Number of digits after the decimal point used for the p-value of
  randomization tests. Not used for `rbci` objects.

## Value

The input object `x`, invisibly.
