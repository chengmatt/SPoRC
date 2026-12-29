# Set up fishery selectivity, retention and catchability for the estimation model

Sets up fishery selectivity and retention (functional forms, time
blocks, continuous time variation and deviations) and fishery
catchability. Time blocks and continuous time variation cannot both be
used for a fleet. Call after
[`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md).

## Usage

``` r
Setup_Mod_Fishsel_and_Q(
  input_list,
  cont_tv_fish_sel = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ""),
  fish_sel_blocks = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ""),
  fish_sel_model,
  Use_fish_q_prior = 0,
  fish_q_prior = NULL,
  fish_q_blocks = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ""),
  fish_q_type = rep("est", input_list$data$n_fish_fleets),
  fish_q_model = NULL,
  sigma_fish_q_spec = "est_all",
  fish_q_rho_spec = "est_all",
  fish_q_rw_init_sigma = NULL,
  fish_q_re_years = NULL,
  fishsel_pe_pars_spec = NULL,
  fish_fixed_sel_pars_spec = NULL,
  fish_q_spec = NULL,
  fish_sel_devs_spec = NULL,
  corr_opt_semipar = NULL,
  Use_fish_selex_prior = 0,
  fish_selex_prior = NULL,
  Use_fish_selex_penalty = 0,
  fish_sel_norm_bins = NULL,
  fish_sel_bin_dev_bins = NULL,
  fish_sel_zero_bins = NULL,
  fish_sel_zero_ages = NULL,
  fishsel_pe_wt = rep(1, input_list$data$n_fish_fleets),
  fishsel_rw_init_sigma = rep(5, input_list$data$n_fish_fleets),
  fishsel_dont_est_dev_first = rep(0, input_list$data$n_fish_fleets),
  cont_tv_fishsel_bin_devs = rep("none", input_list$data$n_fish_fleets),
  fish_selex_penalty = NULL,
  fishsel_devs_shared_bins = NULL,
  fish_sel_devs_pars = NULL,
  fish_sel_devs_form = rep("multiplicative", input_list$data$n_fish_fleets),
  fish_selex_type = "age",
  use_fixed_fish_sel = rep(0, input_list$data$n_fish_fleets),
  fish_sel_input = NULL,
  fish_sel_nonpar_est_bins = NULL,
  fish_sel_sex_offset = rep("none", input_list$data$n_fish_fleets),
  fish_sel_dbnrml_raw = NULL,
  fish_sel_dbnrml_startbin = NULL,
  fish_sel_mean_std = rep("all_years", input_list$data$n_fish_fleets),
  cont_tv_ret_sel = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ""),
  ret_sel_blocks = paste("none_Fleet_", 1:input_list$data$n_fish_fleets, sep = ""),
  ret_sel_model = paste("logist1_Fleet_", 1:input_list$data$n_fish_fleets, sep = ""),
  retsel_pe_pars_spec = NULL,
  ret_fixed_sel_pars_spec = rep("fix_ret_sel_input", input_list$data$n_fish_fleets),
  ret_sel_devs_spec = NULL,
  ret_sel_corr_opt_semipar = NULL,
  Use_ret_selex_prior = 0,
  ret_selex_prior = NULL,
  retsel_devs_shared_bins = NULL,
  retsel_pe_wt = rep(1, input_list$data$n_fish_fleets),
  retsel_rw_init_sigma = rep(5, input_list$data$n_fish_fleets),
  retsel_dont_est_dev_first = rep(0, input_list$data$n_fish_fleets),
  ret_selex_type = "age",
  use_fixed_ret_sel = rep(1, input_list$data$n_fish_fleets),
  ret_sel_input = array(1, dim = c(input_list$data$n_pop, input_list$data$n_regions,
    length(input_list$data$years), input_list$data$n_seas, length(input_list$data$ages),
    input_list$data$n_sexes, input_list$data$n_fish_fleets)),
  ret_sel_nonpar_est_bins = NULL,
  ret_sel_sex_offset = rep("none", input_list$data$n_fish_fleets),
  ret_sel_mean_std = rep("all_years", input_list$data$n_fish_fleets),
  ...
)
```

## Arguments

- input_list:

  Input list from
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
  with `$data`, `$par` and `$map`.

- cont_tv_fish_sel:

  Continuous time variation in selectivity for each fleet, specified as
  `"<type>_Fleet_<f>"` (default = `"none"` for every fleet). Options:

  - `"none"`: Constant over time

  - `"iid"`: Independent deviations on the selectivity parameters

  - `"rw"`: Random walk deviations on the selectivity parameters

  - `"3dmarg"`: 3D GMRF over bin, year and cohort (marginal variance)

  - `"3dcond"`: 3D GMRF over bin, year and cohort (conditional variance)

  - `"2dar1"`: AR1 over bins and years

  Anything other than `"none"` requires `fishsel_pe_pars_spec` and
  `fish_sel_devs_spec`.

- fish_sel_blocks:

  Selectivity time blocks for each fleet, specified as
  `"none_Fleet_<f>"` (one block, the default) or
  `"Block_<b>_Year_<start>-<end>_Fleet_<f>"`, where `"terminal"` can be
  used as the end year. Blocks must cover every model year without
  overlapping.

- fish_sel_model:

  Selectivity form for each fleet (required), specified as
  `"<form>_Fleet_<f>"` or `"<form>_Fleet_<f>_Block_<b>"`. Options:

  - `"logist1"`: Logistic, with \\a\_{50}\\ and slope

  - `"logist2"`: Logistic, with \\a\_{50}\\ and \\a\_{95}\\

  - `"gamma"`: Dome-shaped gamma, with \\a\_{max}\\ and \\\delta\\

  - `"exponential"`: Exponential, with one power parameter

  - `"dbnrml"`: Double normal, with six parameters

  - `"asymplogist1"`, `"asymplogist2"`: `"logist1"` and `"logist2"` with
    an asymptote

  - `"desclogist1"`: Descending logistic, with \\a\_{50}\\ and slope

  - `"dbllogist1"`: Double logistic, an ascending times a descending
    logistic (not rescaled to a maximum of one)

  - `"nonpar"`: Non-parametric on the logit scale, scaled so the mean
    over years and bins is one

  - `"nonparlog"`: Non-parametric on the log scale, scaled so each year
    has a mean of one over `fish_sel_norm_bins`

  - `"nonparfree"`: Non-parametric on the log scale with no scaling (for
    data fit at age, where no catchability is used)

  - `"bicubic"`: Bicubic spline over bins and years, specified as
    `"bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_<f>"`, with
    optional `_Block_<b>`, `_SelStyr_<year>` and `_NSelBins_<n>`

  For the non-parametric forms, one bin should be fixed (left out of the
  estimated bins) when the mean it multiplies is also estimated.
  Parametric forms also accept `_NSelBins_<n>`, which fits the first `n`
  bins and holds the rest at the last fitted bin. See
  [`Get_Selex`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex.md).

- Use_fish_q_prior:

  Whether lognormal priors are used on catchability (default = `0`).
  Options: `0` (no) or `1` (yes).

- fish_q_prior:

  Data frame of catchability priors with columns `region`, `fleet`,
  `block`, `mu` (natural scale) and `sd` (log scale) (default = `NULL`).

- fish_q_blocks:

  Catchability time blocks for each fleet, specified as in
  `fish_sel_blocks` (default = one block per fleet).

- fish_q_type:

  How catchability is obtained for each fleet (default = `"est"`).
  Options:

  - `"est"` (`0`): Estimated

  - `"arith"` (`1`): Solved as the ratio of the mean observed to the
    mean predicted index

  - `"geo"` (`2`): Solved as `exp(mean(log(obs) - log(pred)))`

  `"arith"` and `"geo"` are solved within each block, and `ln_fish_q` is
  fixed for that fleet.

- fish_q_model:

  Process error model for annual catchability deviations for each fleet
  (default = `NULL`, none). Options: `"none"`, `"iid"`, `"rw"`, `"ar1"`
  or `"dsem"` (from
  [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)).
  A fleet with deviations cannot have catchability blocks or
  `fish_q_type` other than `"est"`.

- sigma_fish_q_spec:

  How the standard deviation of the catchability deviations is estimated
  (default = `"est_all"`). Options: `"est_all"`, `"est_shared_r"`,
  `"est_shared_f"`, `"est_shared_r_f"` or `"fix"`.

- fish_q_rho_spec:

  How the AR1 correlation of the catchability deviations is estimated,
  same options as `sigma_fish_q_spec` (default = `"est_all"`). Only used
  under `fish_q_model = "ar1"`.

- fish_q_rw_init_sigma:

  Standard deviation for the first year of a random walk on catchability
  (default = `NULL`, the walk starts at zero).

- fish_q_re_years:

  List with one element per fleet of the year indices (not calendar
  years) where catchability deviations are estimated, or `NULL` for all
  years (default = `NULL`). Deviations in other years are fixed at zero.

- fishsel_pe_pars_spec:

  How the selectivity process error parameters are estimated, one value
  per fleet (default = `NULL`). Required with continuous time variation.
  Options:

  - `"est_all"`: Estimated for every region and sex

  - `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`: Shared
    across regions, sexes, or both

  - `"est_shared_b"`, `"est_shared_r_b"`, `"est_shared_b_s"`,
    `"est_shared_r_b_s"`: As above, with one standard deviation across
    bins (only for non-parametric forms under `"iid"` or `"rw"`)

  - `"est_shared_f_<x>"`: Shared with fleet `x`

  - `"fix"`, `"none"`: Fixed at the starting values

  Deviations shared across regions or fleets in `fish_sel_devs_spec`
  share these in the same way.

- fish_fixed_sel_pars_spec:

  How the selectivity parameters are estimated, one value per fleet
  (default = `NULL`). Options:

  - `"est_all"`: Estimated for every region, block and sex

  - `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`: Shared
    across regions, sexes, or both

  - `"est_shared_f_<x>"`: Shared with fleet `x`

  - `"fix"`: Fixed at the starting values

  - `"fix_fish_sel_input"`: Fixed at `fish_sel_input`, used with
    `use_fixed_fish_sel = 1`

- fish_q_spec:

  How catchability is estimated, one value per fleet (default = `NULL`).
  Options:

  - `"est_all"`: Estimated for every region and block

  - `"est_shared_r"`: Estimated for every block, shared across regions

  - `"fix"`: Fixed at the starting values

  Required when a fishery index is fit. Fleets with an analytical
  `fish_q_type` are set to `"fix"`.

- fish_sel_devs_spec:

  How the selectivity deviations are estimated, one value per fleet
  (default = `NULL`). Required with continuous time variation. Options:

  - `"est_all"`: Estimated for every region, bin (or parameter) and sex

  - `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`: Shared
    across regions, sexes, or both

  - `"est_shared_b"`, `"est_shared_r_b"`, `"est_shared_b_s"`,
    `"est_shared_r_b_s"`: As above, and shared within the bin groups in
    `fishsel_devs_shared_bins` (not for parametric forms under `"iid"`
    or `"rw"`)

  - `"est_shared_f_<x>"`: Shared with fleet `x`

  - `"fix"`, `"none"`: Not estimated

- corr_opt_semipar:

  Which correlations are set to zero under `"3dmarg"`, `"3dcond"` or
  `"2dar1"`, one value per fleet (default = `NULL`, none). Options:

  - `NA`: None

  - `"corr_zero_y"`, `"corr_zero_b"`, `"corr_zero_y_b"`: Year, bin, or
    both

  - `"corr_zero_c"`, `"corr_zero_y_c"`, `"corr_zero_b_c"`,
    `"corr_zero_y_b_c"`: Cohort, alone or with year, bin, or both (only
    for `"3dmarg"` and `"3dcond"`)

- Use_fish_selex_prior:

  Whether priors are used on the selectivity parameters (default = `0`).
  Options: `0` (no) or `1` (yes).

- fish_selex_prior:

  Data frame of selectivity priors with columns `region`, `fleet`,
  `block`, `sex`, `par`, `mu`, `sd`, and optionally `type` (default =
  `NULL`). Options for `type`:

  - `"par"`: Lognormal prior on a selectivity parameter, with `mu` on
    the natural scale and `sd` on the log scale (the default)

  - `"par_normal"`: Normal prior on a selectivity parameter on the
    natural scale

  - `"value"`: Normal prior on selectivity at bin `par`, read in the
    first year of `block`

- Use_fish_selex_penalty:

  Whether a penalty is used to center sets of selectivity parameters
  (default = `0`). Options: `0` (no) or `1` (yes).

- fish_sel_norm_bins:

  List with one element per fleet of the bins that `"nonparlog"`
  selectivity is scaled over, or `NULL` for all bins (default = `NULL`).

- fish_sel_bin_dev_bins:

  List with one element per fleet of the bins that take a freely
  estimated value each year in place of the selectivity form, or `NULL`
  for none (default = `NULL`). For example, `list(1, NULL)`.

- fish_sel_zero_bins:

  List with one element per fleet of the bins with selectivity set to
  zero, or `NULL` for none (default = `NULL`). For example,
  `list(1:2, NULL)`. Ignored for fleets with fixed selectivity.

- fish_sel_zero_ages:

  List with one element per fleet of the ages (as indices) with
  selectivity set to zero under `fish_selex_type = "length"`, or `NULL`
  for none (default = `NULL`). For example, `list(1, NULL)` for a first
  fleet that takes no fish of the first age, whatever their length.
  These fish are not caught, so they are left out of the catch,
  discards, index and compositions. The curve at length and any other
  age are not changed. Also applies to fleets with fixed selectivity.
  Under `fish_selex_type = "age"`, use `fish_sel_zero_bins`.

- fishsel_pe_wt:

  Weight on the selectivity process error likelihood for each fleet
  (default = `1`). `0` turns off that fleet's process error, while the
  deviations are still estimated in the fitted years (projected years
  are fixed at zero).

- fishsel_rw_init_sigma:

  Standard deviation for the first year of a random walk on selectivity
  for each fleet (default = `5`). `NA` starts the walk at zero.

- fishsel_dont_est_dev_first:

  Whether the selectivity deviations start in year 2 for each fleet
  (default = `0`). Options: `0` (no) or `1` (yes). Not allowed with
  `"3dmarg"`, `"3dcond"` or `"2dar1"`.

- cont_tv_fishsel_bin_devs:

  Process error for the `fish_sel_bin_dev_bins` deviations for each
  fleet (default = `"none"`). Options: `"none"`, `"iid"` or `"rw"`.

- fish_selex_penalty:

  Data frame of selectivity centering penalties with columns `region`,
  `fleet`, `block`, `sex`, `par` and `wt` (default = `NULL`). Each row
  adds `wt * log(mean(exp(pars)))^2` over the parameters in `par`.
  Required when `Use_fish_selex_penalty = 1`.

- fishsel_devs_shared_bins:

  List of bins that share one deviation series, e.g.,
  `list(1:5, 6:10, 11:30)` (default = `NULL`). Only used with the
  `"est_shared_b"` options of `fish_sel_devs_spec`.

- fish_sel_devs_pars:

  List with one element per fleet of the selectivity parameters that
  have `"iid"` or `"rw"` deviations, or `NULL` for all parameters
  (default = `NULL`). For example, `list(1:2)` on `"dbllogist1"` lets
  only the ascending limb vary.

- fish_sel_devs_form:

  How `"iid"` or `"rw"` deviations enter the selectivity parameters for
  each fleet (default = `"multiplicative"`). Options: `"multiplicative"`
  or `"additive"`. A list element with one value per parameter can mix
  the two within a fleet.

- fish_selex_type:

  Whether fishery selectivity is age or length based (default =
  `"age"`). Options: `"age"` (`0`) or `"length"` (`1`). `"length"`
  requires length compositions to be fit.

- use_fixed_fish_sel:

  Whether selectivity is fixed at `fish_sel_input` for each fleet
  (default = `0`). Options: `0` (no) or `1` (yes).

- fish_sel_input:

  Fixed selectivity
  `[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_fish_fleets]`
  (default = `NULL`). Required when `use_fixed_fish_sel = 1`.

- fish_sel_nonpar_est_bins:

  Bins that share a parameter in non-parametric selectivity, as a list
  by fleet and block (`[[fleet]][[block]]`) of lists of bin indices
  (default = `NULL`).

- fish_sel_sex_offset:

  How selectivity is linked across sexes for each fleet when
  `n_sexes > 1` (default = `"none"`). Options:

  - `"none"`: Each sex has its own parameters

  - `"par"`: Parameters of later sexes are offsets from the first sex

  - `"scale"`: The curve of later sexes is scaled by
    `exp(ln_fishsel_sex_scale)` (not for the non-parametric forms or
    semi-parametric time variation)

  - `"apical"`: The double normal peaks at `exp(ln_fishsel_sex_scale)`
    rather than one (`"dbnrml"` only)

  - `"par_scale"`, `"par_apical"`: `"par"` combined with `"scale"` or
    `"apical"`

- fish_sel_dbnrml_raw:

  Which limbs of the double normal are left unscaled for each fleet, a
  0/1 matrix `[n_fish_fleets x 2]` (default = `NULL`). Column 1 is the
  ascending limb (not scaled to `p5` at the first bin) and column 2 the
  descending limb (not scaled to `p6`).

- fish_sel_dbnrml_startbin:

  First bin of the double normal for each fleet (default = `NULL`).
  Selectivity below it is the selectivity at the start bin times the
  squared ratio of the bin to the start bin.

- fish_sel_mean_std:

  Whether semi-parametric selectivity (`"3dmarg"`, `"3dcond"` or
  `"2dar1"`) is divided by its mean for each fleet (default =
  `"all_years"`). Options:

  - `"none"` (`0`): Not divided by the mean. The level of selectivity
    comes from the selectivity form and its deviations, and fishing
    mortality and catchability change to match. Not allowed for other
    deviations or for `"nonpar"`, and makes no difference for
    `"nonparlog"` and `"nonparfree"`

  - `"all_years"` (`1`): Divided by the mean over all fitted years and
    bins. This links every year, so `"none"` is faster when the
    deviations are random effects

- cont_tv_ret_sel:

  Continuous time variation in retention for each fleet, same options as
  `cont_tv_fish_sel` (default = `"none"` for every fleet). Anything
  other than `"none"` requires `retsel_pe_pars_spec` and
  `ret_sel_devs_spec`.

- ret_sel_blocks:

  Retention time blocks for each fleet, specified as in
  `fish_sel_blocks` (default = one block per fleet).

- ret_sel_model:

  Retention form for each fleet, same options as `fish_sel_model`
  (default = `"logist1"` for every fleet).

- retsel_pe_pars_spec:

  How the retention process error parameters are estimated, as in
  `fishsel_pe_pars_spec` (default = `NULL`).

- ret_fixed_sel_pars_spec:

  How the retention parameters are estimated, as in
  `fish_fixed_sel_pars_spec` (default = `"fix_ret_sel_input"` for every
  fleet).

- ret_sel_devs_spec:

  How the retention deviations are estimated, as in `fish_sel_devs_spec`
  (default = `NULL`).

- ret_sel_corr_opt_semipar:

  Which retention correlations are turned off, as in `corr_opt_semipar`
  (default = `NULL`).

- Use_ret_selex_prior:

  Whether priors are used on the retention parameters (default = `0`).
  Options: `0` (no) or `1` (yes).

- ret_selex_prior:

  Data frame of retention priors, as in `fish_selex_prior` (default =
  `NULL`).

- retsel_devs_shared_bins:

  List of bins that share one retention deviation series, as in
  `fishsel_devs_shared_bins` (default = `NULL`).

- retsel_pe_wt:

  Weight on the retention process error likelihood for each fleet, as in
  `fishsel_pe_wt` (default = `1`).

- retsel_rw_init_sigma:

  Standard deviation for the first year of a random walk on retention
  for each fleet, as in `fishsel_rw_init_sigma` (default = `5`).

- retsel_dont_est_dev_first:

  Whether the retention deviations start in year 2 for each fleet, as in
  `fishsel_dont_est_dev_first` (default = `0`).

- ret_selex_type:

  Whether retention is age or length based (default = `"age"`). Options:
  `"age"` (`0`) or `"length"` (`1`). When selectivity is also length
  based, retention at age is averaged over the fish the fleet selects
  rather than over every fish of the age. Discards in weight then need
  `fish_waa_selected = 1` in
  [`Setup_Mod_FishIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md)
  for the fish thrown back to weigh less than the fish landed.

- use_fixed_ret_sel:

  Whether retention is fixed at `ret_sel_input` for each fleet (default
  = `1`). Options: `0` (no) or `1` (yes).

- ret_sel_input:

  Fixed retention
  `[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_fish_fleets]`
  (default = `1`, all fish retained).

- ret_sel_nonpar_est_bins:

  Bins that share a parameter in non-parametric retention, as in
  `fish_sel_nonpar_est_bins` (default = `NULL`).

- ret_sel_sex_offset:

  How retention is linked across sexes for each fleet, as in
  `fish_sel_sex_offset` (default = `"none"`). Note that nothing keeps a
  scaled retention curve at or below one.

- ret_sel_mean_std:

  Whether semi-parametric retention is divided by its mean over all
  fitted years and bins for each fleet, as in `fish_sel_mean_std`
  (default = `"all_years"`).

- ...:

  Optional starting values for the selectivity, retention and
  catchability parameters.

## Value

Updated `input_list` with fishery selectivity, retention and
catchability data, parameters and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
