# Draw the dsem grid year by year

Used under a moderated arrow, where there is no single covariance to
draw from. Each year is drawn in the order of `series_order`, each cell
from the cells pointing into it plus an innovation. Known years are kept
as they are.

## Usage

``` r
draw_dsem_recursive(
  dsem_model,
  arrow_value,
  mu_grid,
  n_sims,
  n_cond = 0,
  x_known = NULL,
  start_row = NULL
)
```

## Arguments

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- arrow_value:

  Arrow values, from
  [`get_dsem_arrow_values`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_arrow_values.md).

- mu_grid:

  Series means `[n_yrs x n_series]`.

- n_sims:

  Number of replicates.

- n_cond:

  Number of leading years kept at `x_known` (default = `0`).

- x_known:

  Values for the known years `[n_yrs x n_series]` (default = `NULL`).

- start_row:

  First year of each series, which sits at its mean before then (default
  = `NULL`, the first year for every series).

## Value

Array `[n_yrs x n_series x n_sims]`.
