# Assemble the dsem grid

Builds the dsem matrices, shifts the means by a first-year offset, and
sets the cells of a series with an sd of zero from the cells with an
innovation.

## Usage

``` r
get_dsem_grid(
  dsem_beta,
  ln_dsem_sd,
  x_grid,
  mu_grid,
  dsem_model,
  dsem_cells,
  delta0 = NULL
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

- mu_grid:

  Series means `[year x series]`.

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

- delta0:

  First-year offset for each series (default = `NULL`).

## Value

A list with `x_grid` (solved cells set), `mu_grid` (offsets added),
`parts` and `solve_mat`.
