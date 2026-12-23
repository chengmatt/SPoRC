# Check whether semi-parametric selectivity is mean standardized

Helper function that checks whether each fleet's semi-parametric
selectivity is divided by its mean over all years and bins. This can
only be turned off for fleets with `"3dmarg"`, `"3dcond"` or `"2dar1"`
deviations, and not for `"nonpar"` selectivity.

## Usage

``` r
setup_sel_mean_std(
  sel_mean_std,
  cont_tv_mat,
  sel_model_arr,
  n_fleets,
  what,
  fleet_label
)
```

## Arguments

- sel_mean_std:

  Standardization for each fleet, `"none"` (`0`) or `"all_years"` (`1`).

- cont_tv_mat:

  Time variation of each region and fleet `[n_regions x n_fleets]`.

- sel_model_arr:

  Selectivity forms `[n_regions x n_years x n_fleets]`.

- n_fleets:

  Number of fleets.

- what:

  Argument name used in messages.

- fleet_label:

  Fleet label used in messages.

## Value

Numeric vector `[n_fleets]` of 0/1 flags.
