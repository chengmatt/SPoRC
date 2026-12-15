# Map fishery or survey catchability parameters

Maps `ln_fish_q` or `ln_srv_q` by region, block and fleet. Catchability
is turned off where no aggregated index is used, since at-age index data
do not use a catchability.

## Usage

``` r
do_q_mapping(input_list, q_spec, prefix, fleet_field, fleet_label)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- q_spec:

  How catchability is estimated for each fleet. Options:

  - `"est_all"`: By region, block and fleet

  - `"est_shared_r"`: By block and fleet, shared across regions

  - `"fix"`: All fixed

- prefix:

  `"fish"` or `"srv"`.

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- fleet_label:

  Fleet name used in messages, e.g., `"fishery fleet"`.

## Value

Updated `input_list` with `$map$ln_<prefix>_q`.
