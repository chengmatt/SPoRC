# Set up survey selectivity and catchability

Sets up survey selectivity (functional forms, time blocks, continuous
time variation and deviations), survey catchability (time blocks, how it
is estimated, and deviations), and their priors. Call after
[`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md).

## Usage

``` r
Setup_Mod_Srvsel_and_Q(
  input_list,
  cont_tv_srv_sel = paste("none_Fleet_", 1:input_list$data$n_srv_fleets, sep = ""),
  srv_sel_blocks = paste("none_Fleet_", 1:input_list$data$n_srv_fleets, sep = ""),
  srv_sel_model,
  Use_srv_q_prior = 0,
  srv_q_prior = NULL,
  srv_q_blocks = paste("none_Fleet_", 1:input_list$data$n_srv_fleets, sep = ""),
  srvsel_pe_pars_spec = NULL,
  srv_fixed_sel_pars_spec,
  srv_q_spec = NULL,
  srv_q_type = rep("est", input_list$data$n_srv_fleets),
  srv_sel_devs_spec = NULL,
  corr_opt_semipar = NULL,
  srv_q_model = NULL,
  sigma_srv_q_spec = "est_all",
  srv_q_rho_spec = "est_all",
  srv_q_rw_init_sigma = NULL,
  srv_q_re_years = NULL,
  Use_srv_selex_prior = 0,
  srv_selex_prior = NULL,
  Use_srv_selex_penalty = 0,
  srv_sel_norm_bins = NULL,
  srv_sel_bin_dev_bins = NULL,
  srvsel_pe_wt = rep(1, input_list$data$n_srv_fleets),
  srvsel_rw_init_sigma = rep(5, input_list$data$n_srv_fleets),
  cont_tv_srvsel_bin_devs = rep("none", input_list$data$n_srv_fleets),
  srv_selex_penalty = NULL,
  t_srv = array(1, dim = c(input_list$data$n_regions, input_list$data$n_seas,
    input_list$data$n_srv_fleets)),
  srvsel_devs_shared_bins = NULL,
  srv_sel_devs_pars = NULL,
  srv_sel_devs_form = rep("multiplicative", input_list$data$n_srv_fleets),
  srv_sel_zero_bins = NULL,
  srv_sel_zero_ages = NULL,
  srv_selex_type = "age",
  use_fixed_srv_sel = rep(0, input_list$data$n_srv_fleets),
  srv_sel_input = NULL,
  srv_sel_nonpar_est_bins = NULL,
  srvsel_dont_est_dev_first = rep(0, input_list$data$n_srv_fleets),
  srv_sel_sex_offset = rep("none", input_list$data$n_srv_fleets),
  srv_sel_dbnrml_raw = NULL,
  srv_sel_dbnrml_startbin = NULL,
  srv_sel_mean_std = rep("all_years", input_list$data$n_srv_fleets),
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- cont_tv_srv_sel:

  Continuous time variation in selectivity for each fleet, given as
  `"<type>_Fleet_x"` (default = `"none_Fleet_x"` for every fleet).
  Options:

  - `"none"`: No continuous time variation

  - `"iid"`: iid deviations on the selectivity parameters

  - `"rw"`: Random walk deviations on the selectivity parameters

  - `"3dmarg"`: 3D GMRF over age, year and cohort (marginal variance)

  - `"3dcond"`: 3D GMRF over age, year and cohort (conditional variance)

  - `"2dar1"`: 2D AR1 over bin and year

  Any option other than `"none"` also needs `srvsel_pe_pars_spec` and
  `srv_sel_devs_spec`, and cannot be used with `srv_sel_blocks` for that
  fleet.

- srv_sel_blocks:

  Selectivity time blocks for each fleet, given as
  `"Block_k_Year_a-b_Fleet_x"` (where `a` and `b` are year indices and
  `b` may be `"terminal"`), or `"none_Fleet_x"` for one block (default =
  `"none_Fleet_x"` for every fleet). Cannot be used with continuous time
  variation for the same fleet.

- srv_sel_model:

  Selectivity form for each fleet, given as `"<form>_Fleet_x"`, or
  `"<form>_Fleet_x_Block_k"` when a fleet has several blocks (required).
  Options:

  - `"logist1"`: Logistic, with \\a\_{50}\\ and slope

  - `"logist2"`: Logistic, with \\a\_{50}\\ and \\a\_{95}\\

  - `"gamma"`: Gamma (dome-shaped), with \\a\_{max}\\ and \\\delta\\

  - `"exponential"`: Exponential, with one power parameter

  - `"dbnrml"`: Double normal, with six parameters

  - `"asymplogist1"`: `"logist1"` with an asymptote

  - `"asymplogist2"`: `"logist2"` with an asymptote

  - `"desclogist1"`: Descending logistic, with \\a\_{50}\\ and slope

  - `"dbllogist1"`: Double logistic, an ascending times a descending
    logistic

  - `"nonpar"`: Non-parametric on the logit scale, standardized to a
    mean of one over years and bins

  - `"nonparlog"`: Non-parametric on the log scale, standardized to a
    mean of one in each year over `srv_sel_norm_bins`

  - `"nonparfree"`: Non-parametric on the log scale, not standardized

  - `"bicubic"`: Bicubic spline over bin and year nodes, given as
    `"bicubic_Bin_<n_bin_nodes>_Yr_<n_yr_nodes>_Fleet_x"`

  The optional `_SelStyr_<year>` and `_NSelBins_<n>` suffixes are as in
  `fish_sel_model` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- Use_srv_q_prior:

  Indicator for whether lognormal priors are used on survey catchability
  (default = `0`). `1` uses the priors in `srv_q_prior`.

- srv_q_prior:

  Catchability priors, as a data frame with columns `region`, `fleet`,
  `block`, `mu` (natural scale) and `sd` (log scale), with one row per
  prior (default = `NULL`). Used when `Use_srv_q_prior = 1`.

- srv_q_blocks:

  Catchability time blocks for each fleet, in the same form as
  `srv_sel_blocks` (default = `"none_Fleet_x"` for every fleet).

- srvsel_pe_pars_spec:

  How the selectivity process error parameters are estimated, one value
  per fleet (default = `NULL`). Options:

  - `"est_all"`: Estimated for every region and sex

  - `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`: Shared
    across regions, sexes, or both

  - `"est_shared_b"`, `"est_shared_r_b"`, `"est_shared_b_s"`,
    `"est_shared_r_b_s"`: As above, with one sd across bins

  - `"est_shared_f_x"`: Shared with fleet `x`

  - `"fix"`, `"none"`: Fixed

  Required with continuous time variation. Deviations shared across
  regions or fleets in `srv_sel_devs_spec` share these in the same way.
  See
  [`do_sel_pe_pars_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sel_pe_pars_mapping.md).

- srv_fixed_sel_pars_spec:

  How the fixed-effect selectivity parameters are estimated, one value
  per fleet (required). Options:

  - `"est_all"`: Estimated for every region and sex

  - `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`: Shared
    across regions, sexes, or both

  - `"est_shared_f_x"`: Shared with fleet `x`

  - `"fix"`: Fixed at the starting values

  - `"fix_srv_sel_input"`: Fixed at `srv_sel_input`, used with
    `use_fixed_srv_sel = 1`

  See
  [`do_fixed_sel_pars_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_fixed_sel_pars_mapping.md).

- srv_q_spec:

  How catchability is estimated, one value per fleet (default = `NULL`).
  Options:

  - `"est_all"`: Estimated for every region

  - `"est_shared_r"`: Shared across regions

  - `"fix"`: Fixed at the starting value

  Required when a survey index is fit. Fleets with an analytical
  `srv_q_type` are set to `"fix"`. See
  [`do_q_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_q_mapping.md).

- srv_q_type:

  How catchability is obtained for each fleet (default = `"est"` for
  every fleet). Options:

  - `"est"`: Estimated as `ln_srv_q`

  - `"arith"`: Solved analytically as the ratio of the mean observed to
    the mean predicted index

  - `"geo"`: Solved analytically on the log scale, as
    `exp(mean(log(obs) - log(pred)))`

  The analytical options only use years with observations, are solved
  within each `srv_q_blocks` block, and fix `ln_srv_q`.

- srv_sel_devs_spec:

  How the selectivity deviations are estimated, one value per fleet
  (default = `NULL`). Options:

  - `"est_all"`: Estimated for every region, bin and sex

  - `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`: Shared
    across regions, sexes, or both

  - `"est_shared_b"`, `"est_shared_r_b"`, `"est_shared_b_s"`,
    `"est_shared_r_b_s"`: As above, and shared within the bin groups in
    `srvsel_devs_shared_bins`

  - `"est_shared_f_x"`: Shared with fleet `x`

  - `"fix"`, `"none"`: Not estimated

  Required with continuous time variation. See
  [`do_sel_devs_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sel_devs_mapping.md).

- corr_opt_semipar:

  Which correlations are set to zero under the 3D GMRF and 2D AR1 forms,
  one value per fleet (default = `NULL`). Options are `NA` (none),
  `"corr_zero_y"`, `"corr_zero_b"`, `"corr_zero_y_b"`, `"corr_zero_c"`,
  `"corr_zero_y_c"`, `"corr_zero_b_c"` and `"corr_zero_y_b_c"`, where
  `y`, `b` and `c` are year, bin and cohort. The cohort options are for
  the 3D GMRF forms only.

- srv_q_model:

  Catchability deviations for each fleet (default = `NULL`, none).
  Options:

  - `"none"`: No deviations

  - `"iid"`: iid deviations

  - `"rw"`: Random walk

  - `"ar1"`: AR1

  - `"dsem"`: Set up in
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)

  Catchability is then \\\exp(\ln q\_{r,b,f} + \epsilon\_{r,y,f})\\. A
  fleet with deviations cannot also have `srv_q_blocks` or an analytical
  `srv_q_type`.

- sigma_srv_q_spec:

  How the sd of the catchability deviations is shared across regions and
  fleets (default = `"est_all"`). Options:

  - `"est_all"`: Estimated for every region and fleet

  - `"est_shared_r"`, `"est_shared_f"`, `"est_shared_r_f"`: Shared
    across regions, fleets, or both

  - `"fix"`: Fixed at the starting value

- srv_q_rho_spec:

  How the AR1 correlation of the catchability deviations is shared, with
  the same options as `sigma_srv_q_spec` (default = `"est_all"`). Only
  used under `srv_q_model = "ar1"`.

- srv_q_rw_init_sigma:

  Standard deviation of the first estimated year of a random walk in
  catchability (default = `NULL`). `NULL` starts the random walk at
  zero, so `ln_srv_q` stays the level of the series, while a wide value
  leaves the level free and confounded with `ln_srv_q`.

- srv_q_re_years:

  List with one element per fleet, giving the year indices (not calendar
  years) where that fleet's catchability deviations are estimated, or
  `NULL` for all years (default = `NULL`, all years for every fleet).
  Projection years are always estimated, and years left out are fixed at
  zero. At a fleet's first estimated year, a random walk starts from
  `srv_q_rw_init_sigma` and an AR1 from its stationary sd.

- Use_srv_selex_prior:

  Indicator for whether priors are used on the survey selectivity
  parameters (default = `0`). `1` uses the priors in `srv_selex_prior`.

- srv_selex_prior:

  Selectivity priors, as a data frame with columns `region`, `fleet`,
  `block`, `sex`, `par`, `mu`, `sd` and an optional `type` (default =
  `NULL`). Options for `type`:

  - `"par"` (default): Lognormal prior on one selectivity parameter,
    with `mu` on the natural scale and `sd` on the log scale

  - `"par_normal"`: Normal prior on one selectivity parameter on its
    natural scale, `dnorm(exp(par), mu, sd)`

  - `"value"`: Normal prior on selectivity at one bin (named in `par`)
    in the first year of `block`, on the natural scale

  Used when `Use_srv_selex_prior = 1`.

- Use_srv_selex_penalty:

  Indicator for whether a centering penalty is used on sets of survey
  selectivity parameters (default = `0`). `1` uses the penalties in
  `srv_selex_penalty`.

- srv_sel_norm_bins:

  List with one element per fleet giving the bins that selectivity is
  standardized to a mean of one over, or `NULL` for all bins (default =
  `NULL`). Only used by `"nonparlog"`.

- srv_sel_bin_dev_bins:

  List with one element per fleet giving the bins whose selectivity is
  replaced by a freely estimated annual value,
  \\\exp(\epsilon\_{y,b})\\, or `NULL` for none, e.g. `list(1, NULL)`
  (default = `NULL`). The rest of the curve keeps its functional form.

- srvsel_pe_wt:

  Weight on the selectivity process error likelihood for each fleet
  (default = `1` for every fleet). With `0`, the deviations are still
  estimated but are only informed by the data and any penalties
  (projected years, which have neither, are fixed at zero), and values
  other than `0` or `1` change the meaning of an estimated process error
  sigma. Only applies to `ln_srvsel_devs`.

- srvsel_rw_init_sigma:

  Standard deviation of the first year of a random walk in selectivity,
  for each fleet (default = `5` for every fleet, so the first year is
  effectively free). `NA` starts the random walk at zero under its own
  estimated sigma.

- cont_tv_srvsel_bin_devs:

  Process error on the `srv_sel_bin_dev_bins` deviations, for each fleet
  (default = `"none"` for every fleet). Options are `"none"`, `"iid"`
  and `"rw"` (with an estimated sigma for each bin).

- srv_selex_penalty:

  Centering penalties, as a data frame with columns `region`, `fleet`,
  `block`, `sex`, `par` and `wt` (default = `NULL`). Each row adds
  `wt * (log(mean(exp(pars))))^2` over the parameters in `par` (one
  index, or a list column of index vectors). This sets the scale of a
  non-parametric curve that would otherwise be confounded with
  catchability, and is meant for parameters on the log scale. Required
  when `Use_srv_selex_penalty = 1`.

- t_srv:

  Survey timing as a fraction of the year (annual models) or season
  (seasonal models) `[n_regions x n_seas x n_srv_fleets]` (default = all
  `1`, the end of the period).

- srvsel_devs_shared_bins:

  List of bin groups that share one deviation series, e.g.
  `list(1:5, 6:10, 11:30)` (default = `NULL`). Required when
  `srv_sel_devs_spec` uses an `"est_shared_b"` option.

- srv_sel_devs_pars:

  List with one element per fleet giving the selectivity parameters (in
  the order the form lists them) that `"iid"` or `"rw"` deviations apply
  to, or `NULL` for all parameters (default = `NULL`). Parameters left
  out have no deviations and no process error sd.

- srv_sel_devs_form:

  How `"iid"` or `"rw"` deviations enter the selectivity parameters, for
  each fleet (default = `"multiplicative"` for every fleet). Options:

  - `"multiplicative"`: \\\theta_y = \theta \exp(\epsilon_y)\\

  - `"additive"`: \\\theta_y = \theta + \epsilon_y\\, for parametric
    forms only

  A list element with one value per parameter mixes the two within a
  fleet, as in `fish_sel_devs_form` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- srv_sel_zero_bins:

  List with one element per fleet giving the bins with zero selectivity
  in every year, or `NULL` for none (default = `NULL`). The rest of the
  curve keeps its shape. Ignored for a fleet with fixed selectivity.

- srv_sel_zero_ages:

  List with one element per fleet of the ages (as indices) with
  selectivity set to zero under `srv_selex_type = "length"`, or `NULL`
  for none (default = `NULL`), as `fish_sel_zero_ages` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).
  These fish are left out of the index and the compositions. To leave
  ages out of the index alone, use `srv_idx_ages` in
  [`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md).

- srv_selex_type:

  Whether survey selectivity is age or length based (default = `"age"`).
  Options:

  - `"age"` (`0`): Age-based

  - `"length"` (`1`): Length-based, which requires `fit_lengths = 1` in
    [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)

- use_fixed_srv_sel:

  Indicator for whether each fleet's selectivity is fixed (`1`) or
  estimated (`0`) (default = `0` for every fleet).

- srv_sel_input:

  Fixed survey selectivity
  `[n_pop x n_regions x n_years x n_seas x n_bins x n_sexes x n_srv_fleets]`
  (default = `NULL`). Required when any `use_fixed_srv_sel = 1`.

- srv_sel_nonpar_est_bins:

  Bin groups for non-parametric selectivity, as `[[fleet]][[block]]`,
  where each element is a list of bin vectors that share one estimated
  parameter (default = `NULL`). Bins are ages or lengths, following
  `srv_selex_type`.

- srvsel_dont_est_dev_first:

  Indicator for whether each fleet's selectivity deviations start in the
  second year, so the fixed-effect parameters set the first year
  (default = `0` for every fleet). Useful for non-parametric forms,
  where the first year's deviation and the base parameters are otherwise
  confounded. Not allowed for the 3D GMRF and 2D AR1 forms.

- srv_sel_sex_offset:

  How selectivity is linked across sexes for each fleet when
  `n_sexes > 1` (default = `"none"` for every fleet). Options:

  - `"none"`: Each sex has its own parameters

  - `"par"`: Sexes after the first have additive offsets on the first
    sex's parameters

  - `"scale"`: A constant log-scale offset on the curve of each later
    sex, by region and block

  - `"apical"`: The double normal builds its limbs up to the offset
    rather than one (double normal only)

  - `"par_scale"`, `"par_apical"`: A par offset together with a scale or
    apical offset

  See `fish_sel_sex_offset` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- srv_sel_dbnrml_raw:

  Indicator matrix `[n_srv_fleets x 2]` for double normal fleets
  (default = `NULL`, all `0`). A `1` in column one leaves the ascending
  limb a raw Gaussian rather than anchoring it to `p5` at the first bin,
  and column two does the same for the descending limb and `p6`.

- srv_sel_dbnrml_startbin:

  Bin where each survey's double normal anchors its ascending limb,
  length `n_srv_fleets` (default = `NULL`, the first bin). See
  `fish_sel_dbnrml_startbin` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- srv_sel_mean_std:

  Whether semi-parametric selectivity (`"3dmarg"`, `"3dcond"` or
  `"2dar1"`) is divided by its mean over all fitted years and bins for
  each fleet (default = `"all_years"`). Options: `"none"` (`0`) or
  `"all_years"` (`1`). `"none"` is faster when the deviations are random
  effects, and catchability changes to match. See `fish_sel_mean_std` in
  [`Setup_Mod_Fishsel_and_Q`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md).

- ...:

  Starting values for the selectivity and catchability parameters.

## Value

Updated `input_list` with survey selectivity and catchability data,
parameters and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
