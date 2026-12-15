# Map seasonal apportionment of recruitment

Builds the map for `rec_seas_prop_pars` `[n_pop x (n_seas - 1)]`, the
proportion of annual recruitment in each season on the multinomial logit
scale. Both the parameter and its map are `NULL` when `n_seas = 1`. When
`rec_lag = 0`, seasons before `spawn_seas` are fixed at zero.

## Usage

``` r
do_rec_seas_prop_mapping(input_list, rec_seas_prop_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- rec_seas_prop_spec:

  How `rec_seas_prop_pars` is estimated. Options:

  - `NULL`: Estimated by population and season

  - `"est_shared_pop"`: By season, shared across populations (requires
    `n_seas > 1`)

  - `"fix"`: All values fixed

  `NULL` and `"est_shared_pop"` set `use_fixed_rec_seas_prop` to `0`.

## Value

Updated `input_list` with `$map$rec_seas_prop_pars`.
