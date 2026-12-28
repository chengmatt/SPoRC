# Penalty weights for recruitment that shares a deviation within a year

Populations and regions with the same recruitment deviation in a year
have one residual between them, so each takes one over the number that
share it. Those without an estimated deviation take one.

## Usage

``` r
rec_dev_year_weights(rec_dev_id, recruits, n_yrs)
```

## Arguments

- rec_dev_id:

  Map levels of the recruitment deviations
  `[n_pop x n_regions x n_dev_years]`, `NA` where a deviation is fixed,
  or `NULL` when none are shared.

- recruits:

  Whether each population recruits to each region `[n_pop x n_regions]`.

- n_yrs:

  Number of years. Years after the last deviation share as the last one
  does.

## Value

Weights `[n_pop x n_regions x n_yrs]`.
