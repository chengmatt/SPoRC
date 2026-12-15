# Delta method covariance of derived quantities

Computes \\d \Sigma d'\\. When `cov_obj` holds a precision matrix, it is
solved with rather than inverted.

## Usage

``` r
refpt_quad_form(cov_obj, d)
```

## Arguments

- cov_obj:

  Output of
  [`refpt_par_cov`](https://chengmatt.github.io/SPoRC/dev/reference/refpt_par_cov.md).

- d:

  Sensitivities of each quantity to each parameter
  `[n_quantity x n_par]`.

## Value

Covariance matrix `[n_quantity x n_quantity]`.
