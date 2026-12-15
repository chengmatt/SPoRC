# Build the Cholesky factor of an unstructured correlation matrix

Fills the lower triangle of a matrix (ones on the diagonal) with `pars`
and scales each row to unit length, which gives the Cholesky factor of a
correlation matrix for any parameter values. Used directly where a
dimension is decorrelated (\\z = L^{-1} x\\) rather than the correlation
matrix being formed.

## Usage

``` r
build_us_chol(pars, n)
```

## Arguments

- pars:

  Unconstrained parameters, of length \\n(n-1)/2\\.

- n:

  Matrix dimension.

## Value

An \\n \times n\\ lower triangular matrix with unit-length rows.
