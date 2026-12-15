# Map composition overdispersion (theta) parameters

Maps a composition overdispersion parameter (e.g., `ln_FishAge_theta`)
and its aggregated form (e.g., `ln_FishAge_theta_agg`). Parameters are
turned off for the multinomial likelihood and where no compositions are
used.

## Usage

``` r
do_comp_theta_mapping(
  input_list,
  comp_prefix,
  discard = FALSE,
  has_pop = FALSE,
  fleet_field = "n_fish_fleets"
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- comp_prefix:

  Composition type: `"FishAge"`, `"FishLen"`, `"SrvAge"` or `"SrvLen"`.

- discard:

  Whether the discard compositions are mapped (default = `FALSE`).

- has_pop:

  Whether the population-specific compositions are mapped (default =
  `FALSE`).

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"` (default = `"n_fish_fleets"`).

## Value

Updated `input_list` with the theta mapping.
