# Map regional apportionment of recruitment

Builds the map for `rec_region_prop_pars` `[n_pop x (n_regions - 1)]`,
the proportion of recruits in each region on the multinomial logit
scale. Both the parameter and its map are `NULL` when `n_regions = 1`.

## Usage

``` r
do_rec_region_prop_mapping(input_list, rec_region_prop_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- rec_region_prop_spec:

  How recruitment is apportioned to regions. Options:

  - `NULL`: All proportions estimated

  - `"no_dispersal"`: All recruits enter their natal region (fixed,
    requires `n_regions > 1`)

## Value

Updated `input_list` with `$map$rec_region_prop_pars`. Starting values
are overwritten under `"no_dispersal"`.
