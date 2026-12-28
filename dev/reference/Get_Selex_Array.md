# Build the selectivity array for one selectivity type

Calls
[`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md)
over regions, years, fleets and sexes for one selectivity type
(retention, fishery or survey), and standardizes the result to a mean of
one where the form needs it (`Selex_Model = 5` or semi-parametric time
variation). Fishery, retention and survey selectivity differ only in the
data arrays passed in.

## Usage

``` r
Get_Selex_Array(
  selex_type,
  bins,
  sel_blocks,
  sel_model,
  fixed_sel_pars,
  cont_tv_sel,
  ln_seldevs,
  use_fixed_sel,
  sel_input,
  bicubic_Wbin,
  bicubic_Wyr,
  bicubic_binnodes,
  bicubic_yrnodes,
  n_pop,
  n_regions,
  n_yrs,
  n_proj_yrs_devs,
  n_seas,
  n_ages,
  n_lens,
  n_sexes,
  n_fleets,
  bin_devs = NULL,
  bin_dev_bins = NULL,
  sel_norm_bins = NULL,
  sex_par_offset = NULL,
  sex_scale_offset = NULL,
  sex_apical_offset = NULL,
  sex_scale = NULL,
  nselbins = NULL,
  dbnrml_raw = NULL,
  dbnrml_startbin = NULL,
  devs_additive = NULL,
  zero_bins = NULL,
  sel_mean_std = NULL
)
```

## Arguments

- selex_type:

  Whether selectivity is by age (`0`) or length (`1`).

- bins:

  Bins, `ages` when `selex_type = 0` and `lens` when `selex_type = 1`.

- sel_blocks:

  Selectivity block index `[n_regions x n_yrs x n_fleets]`.

- sel_model:

  Selectivity form `[n_regions x n_yrs x n_fleets]`, as integer codes
  (see
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md)).

- fixed_sel_pars:

  Fixed effect selectivity parameters
  `[n_regions x n_pars x n_blocks x n_sexes x n_fleets]`.

- cont_tv_sel:

  Time variation `[n_regions x n_fleets]`, as integer codes (see
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md)).

- ln_seldevs:

  Selectivity deviations
  `[n_regions x n_yrs_total x n_bins x n_sexes x n_fleets]`.

- use_fixed_sel:

  Whether each fleet's selectivity is estimated (`0`) or taken from
  `sel_input` (`1`), length `n_fleets`.

- sel_input:

  Fixed selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_bins x n_sexes x n_fleets]`.

- bicubic_Wbin, bicubic_Wyr:

  Bicubic spline weights for the bin and year nodes (`Selex_Model = 8`
  only).

- bicubic_binnodes, bicubic_yrnodes:

  Number of bin and year nodes in each block
  `[n_regions x n_yrs x n_fleets]` (`Selex_Model = 8` only).

- n_pop, n_regions, n_yrs, n_proj_yrs_devs, n_seas, n_ages, n_lens,
  n_sexes, n_fleets:

  Model dimensions.

- bin_devs:

  Log-scale deviations that replace selectivity at the bins in
  `bin_dev_bins`
  `[n_regions x n_yrs_total x n_bins x n_sexes x n_fleets]` (default =
  `NULL`). See
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md).

- bin_dev_bins:

  Bins whose selectivity is taken from `bin_devs`, as 0 or 1
  `[n_bins x n_fleets]` (default = `NULL`, none).

- sel_norm_bins:

  Bins averaged over when standardizing under `Selex_Model = 9`, as 0 or
  1 `[n_bins x n_fleets]` (default = `NULL`, all bins).

- sex_par_offset:

  Whether each fleet's parameters for sexes beyond the first are offsets
  added to the first sex's parameters on the transformed (usually log)
  scale, `0` or `1` by fleet (default = `NULL`, all `0`). An offset of
  \\\delta\\ then multiplies the first sex's natural-scale value by
  \\e^{\delta}\\, and an offset of zero gives parameters shared across
  sexes.

- sex_scale_offset:

  Whether each fleet's curve for sexes beyond the first is multiplied by
  `exp(sex_scale[region, block, sex, fleet])`, `0` or `1` by fleet
  (default = `NULL`, all `0`). The scaled curve can exceed one. Not
  allowed with the non-parametric forms or semi-parametric time
  variation, which standardize the scale away.

- sex_apical_offset:

  Whether each fleet's double normal for sexes beyond the first builds
  up to `exp(sex_scale[region, block, sex, fleet])` rather than one, `0`
  or `1` by fleet (default = `NULL`). The first and last bins stay where
  their own parameters put them. Cannot be used with `sex_scale_offset`
  on the same fleet.

- sex_scale:

  Log-scale curve offsets `[n_regions x n_blocks x n_sexes x n_fleets]`,
  used when `sex_scale_offset` or `sex_apical_offset` is set for a fleet
  (default = `NULL`).

- nselbins:

  Plateau bin `[n_regions x n_yrs x n_fleets]` (`0` = none), beyond
  which selectivity is kept at that bin's value for the parametric forms
  (default = `NULL`). See `n_sel_bins` in
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md).

- dbnrml_raw:

  Whether each fleet's double normal limbs are left as raw Gaussians
  rather than anchored to `p5` and `p6`, as 0 or 1 `[n_fleets x 2]`
  (ascending, descending) (default = `NULL`, both anchored). See
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md).

- dbnrml_startbin:

  Bin each fleet's double normal anchors its ascending limb at, length
  `n_fleets` (default = `NULL`, the first bin). See
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md).

- devs_additive:

  Whether each parameter's deviations are added on the natural scale
  (`1`) or multiplied (`0`), `[n_pars x n_fleets]` (default = `NULL`,
  all multiplied). See
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md).

- zero_bins:

  Bins each fleet does not select (`1`), `[n_bins x n_fleets]` (default
  = `NULL`). These are set to zero last, for fleets whose selectivity is
  estimated.

- sel_mean_std:

  Whether each fleet's semi-parametric selectivity is divided by its
  mean over all fitted years and bins, `0` or `1` by fleet (default =
  `NULL`, `1` for every fleet).

## Value

List with `sel`, selectivity at age
`[n_pop x n_regions x n_yrs_total x n_seas x n_ages x n_sexes x n_fleets]`,
and `sel_l`, selectivity at length
`[n_regions x n_yrs_total x n_lens x n_sexes x n_fleets]`. Only the
array matching `selex_type` is filled. For length-based selectivity,
`sel` is filled later through the size-age transition matrix.
