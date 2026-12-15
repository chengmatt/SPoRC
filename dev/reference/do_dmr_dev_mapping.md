# Map discard mortality deviation parameters

Builds the map for `logit_dmr_devs`
`[n_regions x n_years x n_seas x n_fish_fleets]`. Deviations are
estimated where a fleet is fished (catch is used, or the catch
observation is missing rather than zero), with or without discard
observations.

## Usage

``` r
do_dmr_dev_mapping(input_list, dmr_dev_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- dmr_dev_spec:

  Whether discard mortality deviations are estimated. Options:
  `"est_all"` or `"fix"`.

## Value

Updated `input_list` with `$map$logit_dmr_devs`.
