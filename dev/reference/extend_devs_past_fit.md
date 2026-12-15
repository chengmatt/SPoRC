# Extend a fleet's deviations and levels past the fit

The fitted years keep their deviations and levels. Each year past the
fit starts at zero with the sharing of the last fitted year that
estimates a deviation, under new levels, so
[`draw_sel_dev_surface`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sel_dev_surface.md)
draws it fresh.

## Usage

``` r
extend_devs_past_fit(devs, map, n_fit, n_total)
```

## Arguments

- devs:

  Deviations `[n_regions x n_yrs x n_bins x n_sexes x n_fleets]` over at
  least the fitted years.

- map:

  Deviation levels, dimensioned as `devs`, `NA` where fixed.

- n_fit:

  Number of fitted years.

- n_total:

  Number of years in the operating model.

## Value

List with `devs` and `map` over `n_total` years.
