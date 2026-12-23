# Negative log density of the dsem grid

The grid is multivariate normal with mean \\\mu\\ and precision \\Q =
(I - B)^{T} V^{-1} (I - B)\\, evaluated with
[`RTMB::dgmrf`](https://rdrr.io/pkg/RTMB/man/MVgauss.html). When a
series has an sd of zero, its cells are solved from the others and the
density is on the remaining cells, with the precision from
[`get_dsem_Q_oo`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_Q_oo.md).

## Usage

``` r
get_dsem_nLL(
  dsem_beta,
  ln_dsem_sd,
  x_grid,
  mu_grid,
  dsem_model,
  dsem_cells,
  delta0 = NULL,
  grid = NULL
)
```

## Arguments

- dsem_beta:

  Estimated path and covariance coefficients, one per line.

- ln_dsem_sd:

  Estimated sds, one per sd line, log scale.

- x_grid:

  Grid values `[year x series]`.

- mu_grid:

  Series means `[year x series]`, which are the covariate mean, zero for
  a deviation series, and the log deterministic prediction for a numbers
  at age series.

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- dsem_cells:

  Output of
  [`get_dsem_cells`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cells.md).

- delta0:

  First-year offset for each series (default = `NULL`).

- grid:

  Output of
  [`get_dsem_grid`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_grid.md)
  for this call, if already computed (default = `NULL`).

## Value

Negative log density (scalar).
