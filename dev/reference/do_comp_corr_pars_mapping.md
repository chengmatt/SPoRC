# Map composition correlation parameters

Maps the correlation parameters of a logistic normal composition
likelihood (e.g., `FishAge_corr_pars`) and its aggregated form.
Parameters are used under the 1D (`LikeType` 3 or 6) and 2D (`LikeType`
4 or 7) logistic normal, where the 2D form adds a sex correlation when
`n_sexes > 1`. Otherwise they are turned off.

## Usage

``` r
do_comp_corr_pars_mapping(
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

Updated `input_list` with the correlation parameter mapping.
