# Map selectivity process error parameters (fishery, retention or survey)

Maps `fishsel_pe_pars`, `retsel_pe_pars` or `srvsel_pe_pars` under
continuous time-varying selectivity, with up to two log standard
deviations under `"iid"` and `"rw"`, three parameters under `"2dar1"`,
and four under `"3dmarg"` and `"3dcond"`. Deviations shared across
regions, sexes or fleets share these parameters the same way.

## Usage

``` r
do_sel_pe_pars_mapping(
  input_list,
  pe_pars_spec,
  corr_opt_semipar,
  bins,
  sel_devs_spec,
  sel_devs_shared_bins,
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

- pe_pars_spec:

  How the process error parameters are estimated for each fleet.
  Options: `"est_all"`, `"est_shared_r"`, `"est_shared_s"`,
  `"est_shared_r_s"`, the same four with `_b` (one standard deviation
  across bins, e.g., `"est_shared_r_b_s"`), `"est_shared_f_<x>"`,
  `"fix"` or `"none"`.

- corr_opt_semipar:

  Which correlations are turned off for each fleet. Options: `NA`,
  `"corr_zero_y"`, `"corr_zero_b"`, `"corr_zero_y_b"`, `"corr_zero_c"`,
  `"corr_zero_y_c"`, `"corr_zero_b_c"` or `"corr_zero_y_b_c"`, where `y`
  is year, `b` is bin and `c` is cohort (cohort options only for
  `"3dmarg"` and `"3dcond"`).

- bins:

  Number of selectivity bins.

- sel_devs_spec:

  Selectivity deviation option for each fleet, as in
  [`do_sel_devs_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sel_devs_mapping.md).

- sel_devs_shared_bins:

  List of bins that share one deviation series.

- sel_devs_pars:

  List with one element per fleet of the parameters with deviations
  (default = `NULL`, all parameters).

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

Updated `input_list` with `$map$<prefix>sel_pe_pars`.
