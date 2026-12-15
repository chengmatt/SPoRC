# Penalty on discard mortality rate deviations

iid normal penalty on every estimated discard mortality rate deviation.
The estimated set is read from `map_logit_dmr_devs`, so it always
matches what is estimated (including deviations turned off by hand after
setup). By default,
[`do_dmr_dev_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_dmr_dev_mapping.md)
estimates a deviation in every cell that is not a true closure, since
the discard mortality rate is informed through total mortality wherever
a fleet fishes with retention below one.

## Usage

``` r
get_dmr_penalty(
  logit_dmr_devs,
  ln_sigma_dmr,
  map_logit_dmr_devs,
  n_fish_fleets,
  n_yrs,
  n_regions,
  n_seas
)
```

## Arguments

- logit_dmr_devs:

  Discard mortality rate deviations
  `[n_regions x n_yrs x n_seas x n_fish_fleets]`, logit scale.

- ln_sigma_dmr:

  Penalty sd `[n_regions x n_seas x n_fish_fleets]`, log scale.

- map_logit_dmr_devs:

  Map of `logit_dmr_devs`, `NA` where a deviation is fixed.

- n_fish_fleets, n_yrs, n_regions, n_seas:

  Model dimensions.

## Value

Negative log likelihood `[n_regions x n_yrs x n_seas x n_fish_fleets]`,
zero where a deviation is not estimated.
