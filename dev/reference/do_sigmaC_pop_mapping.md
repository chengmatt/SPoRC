# Map population-specific catch observation error parameters

Builds the map for `ln_sigmaC_pop`
`[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`, the log-scale
standard deviation of the population-specific catch observations.

## Usage

``` r
do_sigmaC_pop_mapping(input_list, sigmaC_pop_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigmaC_pop_spec:

  How `ln_sigmaC_pop` is estimated. Options: `"est_all"`, `"fix"`, or
  `"est_shared_"` followed by the dimensions shared across, from `pop`
  (population), `r` (region), `y` (year), `seas` (season) and `f`
  (fleet) in that order and joined by underscores (e.g.,
  `"est_shared_pop_r"`).

## Value

Updated `input_list` with `$map$ln_sigmaC_pop`.
