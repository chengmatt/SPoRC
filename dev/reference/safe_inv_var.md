# Inverse variance for Francis reweighting

Helper function that returns the inverse of the sample variance of `x`,
with `NA` values dropped. Returns `1` when there are fewer than two
values or the variance is zero or not finite.

## Usage

``` r
safe_inv_var(x)
```

## Arguments

- x:

  Numeric vector of standardized residuals.

## Value

Numeric scalar, `1 / var(x)` or `1` where that is undefined.
