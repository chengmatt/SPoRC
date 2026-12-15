# Get the conditional variance of each dsem grid cell

Returns the variance of each unknown cell given the known cells
(observed covariates and years before a series starts), which is the
diagonal of \\(Q\_{UU})^{-1}\\. This is the \\v\\ in the \\v/2\\
lognormal bias correction that keeps recruitment at its mean.

## Usage

``` r
get_dsem_margvar(
  dsem_beta,
  ln_dsem_sd,
  x_grid,
  dsem_model,
  dsem_cells,
  known_cell
)
```

## Arguments

- dsem_beta:

  Estimated path and covariance coefficients, one per line.

- ln_dsem_sd:

  Estimated sds, one per sd line, log scale.

- x_grid:

  Grid values `[year x series]`, needed when an arrow is moderated
  (default = `NULL`).

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

- known_cell:

  Logical vector over the `n_grid_yrs * n_series` cells (years within
  series), `TRUE` where the value is known.

## Value

A matrix of variances `[year x series]`, zero in the known cells.
