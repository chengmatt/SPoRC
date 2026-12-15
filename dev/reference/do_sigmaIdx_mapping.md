# Map the estimated index observation error

Maps the estimated index standard deviation (one value per fleet) for
[`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
and
[`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md).

## Usage

``` r
do_sigmaIdx_mapping(input_list, spec, fleet_field, par_name, fleet_map = NULL)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- spec:

  How the estimated standard deviation is used. Options: `"fix"`,
  `"est_additive"` (added to the standard errors), `"est_quadrature"`
  (added in quadrature) or `"est_replace"` (replaces the standard
  errors).

- fleet_field:

  `"n_fish_fleets"` or `"n_srv_fleets"`.

- par_name:

  Parameter name, e.g., `"ln_sigmaSrvIdx"`.

- fleet_map:

  Integer vector with one value per fleet, where equal values share a
  parameter and `NA` fixes a fleet (default = `NULL`, one per fleet).

## Value

Updated `input_list` with the parameter mapping.
