# Map selectivity parameters (fishery, retention or survey)

Maps `fish_fixed_sel_pars`, `ret_fixed_sel_pars` or `srv_fixed_sel_pars`
by region, bin, block, sex and fleet, for the parametric and
non-parametric forms.

## Usage

``` r
do_fixed_sel_pars_mapping(
  input_list,
  sel_pars_spec,
  bins,
  sel_nonpar_est_bins,
  prefix,
  fleet_field,
  use_field,
  fleet_label
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sel_pars_spec:

  How the selectivity parameters are estimated for each fleet. Options:

  - `"est_all"`: By region, block, sex and fleet

  - `"est_shared_r"`: Shared across regions

  - `"est_shared_s"`: Shared across sexes

  - `"est_shared_r_s"`: Shared across regions and sexes

  - `"est_shared_f_<x>"`: Same parameters as fleet `x`

  - `"fix"`: All fixed

  - `"fix_<prefix>_sel_input"`: Selectivity fixed at the input array
    (required when `use_fixed_<prefix>_sel = 1`)

- bins:

  Number of selectivity bins.

- sel_nonpar_est_bins:

  Bins that share a parameter in non-parametric selectivity, as a list
  by fleet and block (`[[fleet]][[block]]`).

- prefix:

  `"fish"`, `"ret"` or `"srv"`.

- fleet_field:

  `"n_fish_fleets"` (fishery and retention) or `"n_srv_fleets"`.

- use_field:

  Name of the use data read by
  [`sel_has_data`](https://chengmatt.github.io/SPoRC/dev/reference/sel_has_data.md):
  `"Catch"` (fishery and retention) or `"SrvIdx"`.

- fleet_label:

  Fleet name used in messages, e.g., `"fishery fleet"`.

## Value

Updated `input_list` with `$map$<prefix>_fixed_sel_pars`.
