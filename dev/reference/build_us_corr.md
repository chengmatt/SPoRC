# Build an unstructured correlation matrix

Returns an \\n \times n\\ correlation matrix from \\n(n-1)/2\\
unconstrained parameters, formed as \\L L^{T}\\ with \\L\\ from
[`build_us_chol`](https://chengmatt.github.io/SPoRC/dev/reference/build_us_chol.md).
The matrix is positive definite for any parameter values.

## Usage

``` r
build_us_corr(pars, n)
```

## Arguments

- pars:

  Unconstrained parameters, of length \\n(n-1)/2\\.

- n:

  Number of ages.

## Value

An \\n \times n\\ correlation matrix.
