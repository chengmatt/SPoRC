# Map growth parameters

Builds the maps for the growth parameters, their time-varying deviations
and the semi-parametric deviations in mean length at age.

## Usage

``` r
do_growth_mapping(
  input_list,
  growth_spec,
  growth_fix,
  tv_vals,
  tv_active,
  growth_tv_spec,
  growth_tv_sigma_spec,
  semipar_val,
  growth_semipar_spec,
  semipar_age_idx,
  semipar_yr_idx,
  growth_pop_group = rep(1, input_list$data$n_pop)
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`, with the growth parameters
  already set up.

- growth_spec:

  How the growth parameters are estimated. Options: `"est_all"`,
  `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`, any of these
  with `pop` (e.g., `"est_shared_pop_r"`), or `"fix"`.

- growth_fix:

  Logical vector with one entry per growth parameter, `TRUE` for
  parameters that are fixed.

- tv_vals:

  Time variation of each growth parameter: `0` (none), `1` (iid or DSEM)
  or `2` (random walk).

- tv_active:

  Years where each parameter's deviations are estimated
  `[n_years x n_growth_pars]`.

- growth_tv_spec:

  How the deviations are shared across populations, regions and sexes.

- growth_tv_sigma_spec:

  Whether the process error of the deviations is estimated. Options:
  `"fix"` or `"est"`.

- semipar_val:

  Semi-parametric form: `0` (none), `1` (iid), `2` (random walk), `3`
  (`3dmarg`), `4` (`3dcond`) or `5` (`2dar1`).

- growth_semipar_spec:

  Whether the semi-parametric process error parameters are estimated.

- semipar_age_idx:

  Age indices of the semi-parametric deviations.

- semipar_yr_idx:

  Year indices of the semi-parametric deviations.

- growth_pop_group:

  Group of each population `[n_pop]`. Populations in the same group
  share their growth when a specification shares over populations.

## Value

Updated `input_list` with the growth maps, and copies of the deviation
maps in `$data`.
