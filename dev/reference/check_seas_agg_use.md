# Check that a seasonally aggregated data source has one observation per year

Under `"aggSeas"` the prediction is a year total, so only one season can
be turned on in each region and year.

## Usage

``` r
check_seas_agg_use(use_arr, seas_agg, arg_name)
```

## Arguments

- use_arr:

  Use array `[n_regions x n_years x n_seas x n_fleets]`, or
  `[n_regions x n_years x n_seas x n_obs_ages x n_sexes x n_fleets]` for
  an at-age data source, with a leading `n_pop` dimension for a
  population-specific data source.

- seas_agg:

  Integer vector from
  [`parse_seas_agg_spec`](https://chengmatt.github.io/SPoRC/dev/reference/parse_seas_agg_spec.md).

- arg_name:

  Name of the `Use` argument, used in error messages.

## Value

`NULL`, invisibly. Called for its error.
