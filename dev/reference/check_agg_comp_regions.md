# Warn when an aggregated composition is flagged outside region one

An aggregated composition (`"agg"`) is summed over every region and sex
and kept in region one. Since the likelihood reads the first region
flagged, a flag in any other region gives a warning.

## Usage

``` r
check_agg_comp_regions(use_arr, comp_type, arg_name)
```

## Arguments

- use_arr:

  Use array `[n_regions x n_years x n_seas x n_fleets]`, with a leading
  `n_pop` dimension for a population-specific data source.

- comp_type:

  Composition type matrix `[n_years x n_fleets]`, where `0` is
  aggregated.

- arg_name:

  Name of the `Use` argument, used in the warning.

## Value

`NULL`, invisibly. Called for its warning.
