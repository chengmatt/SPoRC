# Map selectivity deviations (fishery, retention or survey)

Maps `ln_fishsel_devs`, `ln_retsel_devs` or `ln_srvsel_devs` by region,
year, bin, sex and fleet. Under `"iid"` and `"rw"` the active bins
follow the number of selectivity parameters, and under `"3dmarg"`,
`"3dcond"` and `"2dar1"` every bin is active.

## Usage

``` r
do_sel_devs_mapping(
  input_list,
  sel_devs_spec,
  sel_devs_shared_bins,
  bins,
  dont_est_dev_first = NULL,
  sel_devs_pars = NULL,
  prefix,
  fleet_field,
  use_field,
  fleet_label
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sel_devs_spec:

  How the deviations are estimated for each fleet. Options: `"est_all"`,
  `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`,
  `"est_shared_b"`, `"est_shared_r_b"`, `"est_shared_b_s"`,
  `"est_shared_r_b_s"`, `"est_shared_f_<x>"`, `"fix"` or `"none"`.

- sel_devs_shared_bins:

  List of bins that share one deviation, e.g., `list(1:5, 6:10)`.
  Required for the `"est_shared_b"` options.

- bins:

  Number of selectivity bins.

- dont_est_dev_first:

  Whether the deviations start in year 2 for each fleet, `0` or `1`
  (default = `NULL`, no). Not allowed with `"3dmarg"`, `"3dcond"` or
  `"2dar1"`.

- sel_devs_pars:

  List with one element per fleet of the parameters with `"iid"` or
  `"rw"` deviations (default = `NULL`, all parameters). For example,
  `list(1:2)` on a double logistic lets only the ascending limb vary.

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

Updated `input_list` with `$map$ln_<prefix>sel_devs` and a copy in
`$data`.
