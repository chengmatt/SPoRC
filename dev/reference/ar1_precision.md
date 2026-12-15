# Precision matrix of a stationary AR(1) with unit marginal variance

Returns the inverse of the AR(1) correlation matrix \\\rho^{\|i-j\|}\\,
which is tridiagonal.

## Usage

``` r
ar1_precision(n, rho)
```

## Arguments

- n:

  Length of the series.

- rho:

  Correlation between neighboring elements.

## Value

An \\n \times n\\ tridiagonal precision matrix.
