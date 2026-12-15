# Get the value of each dsem arrow from the parameter vectors

A path or covariance line takes its coefficient from `dsem_beta`, an sd
line takes `exp(ln_dsem_sd)`, a line with `NA` for its name keeps the
value given, and a line named after a series is set to zero (its value
changes by year and is read from the grid when the matrices are filled).

## Usage

``` r
get_dsem_arrow_values(dsem_beta, ln_dsem_sd, dsem_model)
```

## Arguments

- dsem_beta:

  Estimated path and covariance coefficients, one per line.

- ln_dsem_sd:

  Estimated sds, one per sd line, log scale.

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

## Value

A vector with one value per arrow, in the order of the arrows.
