# Fill in a selectivity penalty weight specification

Helper function that turns a user's selectivity penalty weights into the
full named list read by
[`Get_Selex_Smoothness_Penalty`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Smoothness_Penalty.md),
one per fleet.

## Usage

``` r
resolve_sel_pen_wts(pen_wts, n_fleets = 1)
```

## Arguments

- pen_wts:

  Named numeric vector or list of weights, or `NULL` for no penalties.
  Names can be `"smooth_bin_curve"`, `"smooth_bin_diff"`,
  `"smooth_yr_diff"`, `"smooth_yr_curve"`, `"smooth_dome"` and
  `"smooth_mean_center"`, each a scalar or one value per model year
  (default `0`), plus `"bin_range"` (the first and last bin the
  penalties act over), `"normalize"` (default `TRUE`) and
  `"yr_diff_ref"`. An unnamed list with one specification per fleet
  gives each fleet its own.

- n_fleets:

  Number of fleets (default = `1`).

## Value

List of length `n_fleets`, each a named list with the six penalty
weights, `normalize`, plus `bin_range` and `yr_diff_ref` when given.
