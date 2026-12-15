# Map catch observation error (sigmaC) parameters

Builds the map for `ln_sigmaC`
`[n_regions x n_years x n_seas x n_fish_fleets]`, the log-scale standard
deviation of the aggregated catch observations. An error is given when a
parameter is informed by fewer than two catch observations, and a
warning when fewer than five.

## Usage

``` r
do_sigmaC_mapping(input_list, sigmaC_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigmaC_spec:

  How `ln_sigmaC` is estimated. Options: `"est_all"` (by region, year,
  season and fleet), `"fix"`, or `"est_shared_"` followed by the
  dimensions shared across, from `r` (region), `y` (year), `seas`
  (season) and `f` (fleet) in that order and joined by underscores
  (e.g., `"est_shared_r_y"`).

## Value

Updated `input_list` with `$map$ln_sigmaC`.
