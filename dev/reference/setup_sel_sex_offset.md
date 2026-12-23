# Set up selectivity sex offsets for one selectivity type

Helper function that reads each fleet's sex offset, stores the flags,
and builds the scale offset parameters and their map. A `"par"` offset
makes the parameters of the later sexes offsets on the first sex's
parameters, a `"scale"` offset is a constant log-scale offset on a later
sex's whole curve, and an `"apical"` offset is an offset on the height
of the double normal, each estimated by region and block.

## Usage

``` r
setup_sel_sex_offset(
  input_list,
  sex_offset,
  prefix,
  n_fleets,
  fleet_label,
  sel_model_arr,
  cont_tv_mat,
  max_blks,
  sel_blocks = NULL,
  fixed_spec = NULL,
  starting_values = list(),
  sel_mean_std = rep(1, n_fleets)
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sex_offset:

  Sex offset of each fleet, `"none"`, `"par"`, `"scale"`, `"par_scale"`,
  `"apical"` or `"par_apical"`.

- prefix:

  Selectivity type, `"fish"`, `"ret"` or `"srv"`.

- n_fleets:

  Number of fleets.

- fleet_label:

  Fleet label used in messages.

- sel_model_arr:

  Selectivity forms `[n_regions x n_years x n_fleets]`, used to refuse a
  scale offset on the mean-standardized forms (`5` and `9`) and an
  apical offset on any form but the double normal.

- cont_tv_mat:

  Time variation of each region and fleet `[n_regions x n_fleets]`, used
  to refuse a scale offset under the semi-parametric forms (`3` to `5`).

- max_blks:

  Maximum number of selectivity blocks.

- sel_blocks:

  Selectivity blocks `[n_regions x n_years x n_fleets]`, so offsets are
  only estimated for the blocks a fleet has (default = `NULL`).

- fixed_spec:

  Fixed parameter specification of each fleet (default = `NULL`), used
  to refuse a par offset with `"est_shared_s"` or `"est_shared_r_s"`.

- starting_values:

  List of user starting values (default =
  [`list()`](https://rdrr.io/r/base/list.html)).

- sel_mean_std:

  Whether each fleet's semi-parametric selectivity is mean standardized,
  `0` or `1` (default = `1` for every fleet). A scale offset is allowed
  when it is not.

## Value

Updated `input_list` with the offset flags, scale parameters and map.
