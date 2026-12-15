# Extend a deviation map over the operating model's years

Years past the fit are active in every column the fit varies, under new
levels that follow the sharing of that column's last active fitted year.
Years the operating model does not run are dropped.

## Usage

``` r
sim_map_over_years(map, n_yrs)
```

## Arguments

- map:

  Deviation levels `[n_pop x n_regions x n_yrs x n_bins x n_sexes]`,
  `NA` where fixed.

- n_yrs:

  Number of years in the operating model.

## Value

The map with `n_yrs` years.
