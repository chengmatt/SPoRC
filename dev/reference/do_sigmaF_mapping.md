# Map fishing mortality process error (sigmaF) parameters

Builds the map for `ln_sigmaF` `[n_regions x n_seas x n_fish_fleets]`,
the log-scale standard deviation of the fishing mortality deviations.

## Usage

``` r
do_sigmaF_mapping(input_list, sigmaF_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigmaF_spec:

  How `ln_sigmaF` is estimated. Options: `"est_all"` (by region, season
  and fleet), `"fix"`, or `"est_shared_"` followed by the dimensions
  shared across, from `r` (region), `seas` (season) and `f` (fleet) in
  that order and joined by underscores (e.g., `"est_shared_r_seas"`).

## Value

Updated `input_list` with `$map$ln_sigmaF`.
