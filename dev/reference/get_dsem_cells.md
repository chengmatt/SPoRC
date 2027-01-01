# Get the grid cells each dsem arrow lands on

Helper function that places each arrow in \\I - B\\ and \\\Gamma\\.
Cells of the year by series grid are numbered series by series, with
years within a series, and a path from series `j` to series `k` at lag
`L` fills row `(t, k)` and column `(t - L, j)` of \\B\\ for every year
`t > L`. Cells before a series starts sit at their mean, with no path
through them and no density of their own.

## Usage

``` r
get_dsem_cells(dsem_model, n_grid_yrs, start_row = NULL)
```

## Arguments

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- n_grid_yrs:

  Number of years in the grid.

- start_row:

  First grid row of each series (default = `NULL`, the first year for
  every series).

## Value

A list with:

- `n_cells`, `n_grid_yrs`:

  Grid size

- `start_row`:

  First grid row of each series

- `IminusB`, `Gamma`:

  For each matrix, a numbered sparse template (`m`), the entry filling
  each stored value (`slot_entry`), the arrow behind each entry
  (`entry_arrow`, `0` for the diagonal of \\I - B\\), and the row,
  column and year of each entry (`entry_row`, `entry_col`, `entry_yr`)

- `has_cov`, `has_mod`, `has_lead`:

  Whether any arrow is a covariance, is moderated, or has a negative lag

- `det_is_one`:

  Whether the cells can be ordered so that everything an arrow comes
  from is set before what it points to

- `project_k`, `obs_idx`, `unobs_idx`:

  Cells of the series with an sd of zero, and the split of cells into
  those that keep their innovation and those that are solved. Cells
  before a series starts are in neither

- `solve_uu_identity`, `solve_has_ou`:

  Whether no path runs between two solved cells, and whether any path
  runs from a solved cell into one that keeps its innovation, read by
  [`get_dsem_solve_mat`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_solve_mat.md)
  and
  [`get_dsem_Q_oo`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_Q_oo.md)

- `needs_dense_logdet`:

  Whether a random effect enters the precision
