# Get the precision matrix of the dsem grid

Returns \\Q = (I - B)^{T} V^{-1} (I - B)\\, the inverse covariance of
the grid (the same form as
[`Get_3d_precision`](https://chengmatt.github.io/SPoRC/dev/reference/Get_3d_precision.md)).

## Usage

``` r
get_dsem_precision(
  dsem_beta,
  ln_dsem_sd,
  dsem_model,
  dsem_cells,
  x_grid = NULL
)
```

## Arguments

- dsem_beta:

  Estimated path and covariance coefficients, one per line.

- ln_dsem_sd:

  Estimated sds, one per sd line, log scale.

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

- x_grid:

  Grid values `[year x series]`, needed when an arrow is moderated
  (default = `NULL`).

## Value

A sparse precision matrix dimensioned by `n_grid_yrs * n_series`.
