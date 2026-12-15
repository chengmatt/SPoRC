# Truncate index covariances and index weights for one retrospective peel

Helper function used within
[`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md).
A multivariate normal index likelihood uses one covariance row per
observation used (ordered by region, then year, then season), so the
covariance is cut to the observations a peel keeps. Index weights
supplied by year are truncated as well. Called after any data lags are
applied.

## Usage

``` r
truncate_idx_cov(retro_data, data)
```

## Arguments

- retro_data:

  Truncated data list from
  [`truncate_yr`](https://chengmatt.github.io/SPoRC/dev/reference/truncate_yr.md),
  with any data lags already applied.

- data:

  Full data list the peel was taken from.

## Value

`retro_data` with its index covariances and index weights matching the
observations the peel kept.
