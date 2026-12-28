# Set up biological inputs for the estimation model

Sets up weight at age, maturity at age, ageing error, the size-age
transition and growth, natural mortality, and the state-space numbers at
age. Call after
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Usage

``` r
Setup_Mod_Biologicals(
  input_list,
  WAA,
  WAA_fish = NULL,
  WAA_srv = NULL,
  MatAA,
  addtocomp = NULL,
  comp_const_obs = NULL,
  addtofishidx = NULL,
  addtosrvidx = NULL,
  addtotag = NULL,
  AgeingError = NULL,
  AgeingError_fish = NULL,
  AgeingError_srv = NULL,
  Use_M_prior = 0,
  M_prior = NULL,
  fit_lengths = 0,
  SizeAgeTrans = NULL,
  SizeAgeTrans_fish = NULL,
  SizeAgeTrans_srv = NULL,
  do_caal = 0,
  growth_model = "none",
  growth_spec = "est_all",
  growth_pop_group = NULL,
  growth_settle_time = NULL,
  growth_fix = NULL,
  growth_tv_model = NULL,
  growth_tv_years = NULL,
  growth_tv_link = "log",
  growth_par_bounds = NULL,
  growth_tv_sigma_spec = "fix",
  growth_tv_spec = "est_all",
  growth_tv_type = "curve",
  growth_rw_init_sigma = 5,
  growth_semipar = "none",
  growth_semipar_spec = "fix",
  growth_semipar_ages = NULL,
  growth_semipar_years = NULL,
  LenBinMap = NULL,
  CAAL_LenBinMap = NULL,
  growth_A1 = NULL,
  growth_A2 = NULL,
  growth_len_lower = NULL,
  growth_L0 = NULL,
  growth_cv_type = "len",
  growth_sd_type = "cv",
  growth_dist = "normal",
  growth_plus_group = "mixture",
  waa_model = "data",
  wt_len_pars = NULL,
  M_spec = "est_ln_M",
  M_popblk_spec = "constant",
  M_ageblk_spec = "constant",
  M_regionblk_spec = "constant",
  M_yearblk_spec = "constant",
  M_seasblk_spec = "constant",
  M_sexblk_spec = "constant",
  Fixed_natmort = NULL,
  NAA_re = "none",
  NAA_re_ages = NULL,
  NAA_re_years = NULL,
  NAA_re_seasons = "annual",
  NAA_re_season = "iid",
  NAA_re_season_spec = "est_all",
  NAA_re_where = NULL,
  NAA_pe_spec = "est_all",
  NAA_sigma_spec = "est",
  NAA_re_region = "iid",
  NAA_re_region_spec = "est_all",
  NAA_re_pop = "iid",
  NAA_re_sex = "iid",
  NAA_sigma_popblk_spec = "constant",
  NAA_sigma_regionblk_spec = "constant",
  NAA_sigma_yearblk_spec = "constant",
  NAA_sigma_seasblk_spec = "constant",
  NAA_sigma_ageblk_spec = "constant",
  NAA_sigma_sexblk_spec = "constant",
  ...
)
```

## Arguments

- input_list:

  Input list from
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
  with `$data`, `$par` and `$map`.

- WAA:

  Spawning weight at age
  `[n_pop x n_regions x n_years x n_seas x n_ages x n_sexes]`
  (required). Also used for `WAA_fish` and `WAA_srv` when those are
  `NULL`.

- WAA_fish:

  Fishery weight at age, dimensioned as `WAA` with `n_fish_fleets` added
  at the end (default = `NULL`, `WAA` is used).

- WAA_srv:

  Survey weight at age, dimensioned as `WAA` with `n_srv_fleets` added
  at the end (default = `NULL`, `WAA` is used).

- MatAA:

  Maturity at age, same dimensions as `WAA` (required). Only
  `WAA * MatAA` is used for spawning biomass, so fecundity at age can be
  supplied as `MatAA = fecundity / WAA` (not exact under
  `waa_model = "wt_len"`). Maturity at the first age must be `0` under
  `rec_lag = 0`.

- addtocomp:

  Deprecated, use
  [`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
  (default = `NULL`). Constant added to composition proportions.

- comp_const_obs:

  Deprecated, use
  [`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
  (default = `NULL`). Whether `addtocomp` is also added to the observed
  proportions that weight the multinomial likelihood (`1`) or not (`0`).

- addtofishidx:

  Deprecated, use
  [`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
  (default = `NULL`). Constant added to fishery indices.

- addtosrvidx:

  Deprecated, use
  [`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
  (default = `NULL`). Constant added to survey indices.

- addtotag:

  Deprecated, use
  [`Setup_Mod_Weighting`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
  (default = `NULL`). Constant added to tag recoveries.

- AgeingError:

  Ageing error, either `[n_ages x n_obs_ages]` (same in all years) or
  `[n_years x n_ages x n_obs_ages]` (default = `NULL`, identity matrix).
  Each row is the probability of a modeled age being observed in each
  observed age bin, and sums to one (or zero to drop that age). The
  observed age bins set the dimensions of `ObsCatchAA`, `ObsDiscardAA`
  and `ObsSrvIdxAA`. When the observed ages are a subset of the modeled
  ages, use a shifted identity such as
  `diag(1, n_ages)[, obs_age_index]`.

- AgeingError_fish:

  Fleet-specific ageing error for fishery fleets,
  `[n_ages x n_obs_ages x n_fish_fleets]` or with `n_years` first
  (default = `NULL`, `AgeingError` is used). Every fleet must use the
  same observed age bins.

- AgeingError_srv:

  Fleet-specific ageing error for survey fleets,
  `[n_ages x n_obs_ages x n_srv_fleets]` or with `n_years` first
  (default = `NULL`, `AgeingError` is used).

- Use_M_prior:

  Whether a lognormal prior is used on natural mortality (default =
  `0`). Options: `0` (no) or `1` (yes).

- M_prior:

  Data frame of natural mortality priors with columns `popblk`,
  `regionblk`, `yearblk`, `ageblk`, `sexblk`, `mu` (natural scale),
  `sd`, and optionally `seasblk` (default = `NULL`). The block columns
  are block numbers from the `M_*blk_spec` arguments, not ages or years.

- fit_lengths:

  Whether length compositions are fit (default = `0`). Options: `0` (no)
  or `1` (yes). Requires `SizeAgeTrans` or a growth model.

- SizeAgeTrans:

  Size-age transition
  `[n_pop x n_regions x n_years x n_seas x n_lens x n_ages x n_sexes]`,
  which sums to one over lengths for each age (default = `NULL`).
  Required when `fit_lengths = 1` and `growth_model = "none"`.

- SizeAgeTrans_fish:

  Fleet-specific size-age transition for fishery fleets, dimensioned as
  `SizeAgeTrans` with `n_fish_fleets` added at the end (default =
  `NULL`, `SizeAgeTrans` is used). Only used under
  `growth_model = "none"`.

- SizeAgeTrans_srv:

  Fleet-specific size-age transition for survey fleets, dimensioned as
  `SizeAgeTrans` with `n_srv_fleets` added at the end (default = `NULL`,
  `SizeAgeTrans` is used). Only used under `growth_model = "none"`.

- do_caal:

  Whether numbers at length and age are computed for conditional age at
  length (default = `0`). Options: `0` (no) or `1` (yes). Requires
  `fit_lengths = 1`.

- growth_model:

  Growth model (default = `"none"`). Options:

  - `"none"` (`0`): `SizeAgeTrans` and weight at age are data

  - `"vb_schnute"` (`1`): von Bertalanffy in the Schnute form, with `L1`
    at `growth_A1`, `L2` at `growth_A2`, `K`, and `CV1` and `CV2` at the
    two reference ages

  - `"richards"` (`2`): Richards, which adds `rho` (`rho = 1` is von
    Bertalanffy)

  Growth models require `fit_lengths = 1` and ignore `SizeAgeTrans`.

- growth_spec:

  How the growth parameters are estimated (default = `"est_all"`).
  Options:

  - `"est_all"`: By population, region and sex

  - `"est_shared_r"`: Shared across regions

  - `"est_shared_s"`: Shared across sexes

  - `"est_shared_r_s"`: Shared across regions and sexes

  - `"est_shared_pop"`: Shared across the populations in each
    `growth_pop_group`

  - `"est_shared_pop_r"`, `"est_shared_pop_s"`, `"est_shared_pop_r_s"`:
    Shared across those populations, and across regions, sexes or both

  - `"fix"`: All fixed

- growth_pop_group:

  Group of each population `[n_pop]`, for a `growth_spec` or
  `growth_tv_spec` shared across populations (default = `NULL`, all in
  one group). Populations with the same number share their growth
  parameters, such as the winter and summer recruits of one stock.

- growth_settle_time:

  Years from the start of the year to when each population starts
  growing `[n_pop]` (default = `NULL`, all zero), at least zero and
  below one. A population whose recruits enter in July of a year
  starting in January has `0.5`, so its fish are half a year behind on
  the growth curve. `growth_A1` and `growth_A2` are then ages since
  growth started.

- growth_fix:

  Logical vector with one entry per growth parameter (`L1`, `L2`, `K`,
  `CV1`, `CV2`, `rho`), `TRUE` for parameters that are fixed (default =
  `NULL`).

- growth_tv_model:

  Time variation of each growth parameter (default = `NULL`, none). A
  vector with one entry per growth parameter, or named by parameter.
  Options:

  - `"none"` (`0`): Constant

  - `"iid"` (`1`): Independent deviations

  - `"rw"` (`2`): Random walk deviations

  - `"dsem"`: Deviations from the DSEM in
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)

- growth_tv_years:

  Calendar years where the growth deviations are estimated (default =
  `NULL`, all years). A vector for all time-varying parameters or a list
  named by parameter. Projected years (`n_proj_yrs_devs`) are always
  estimated.

- growth_tv_link:

  Scale of the growth deviations (default = `"log"`). Options:

  - `"log"` (`0`): Multiplicative on the parameter

  - `"logit"` (`1`): Bounded by `growth_par_bounds`

- growth_par_bounds:

  Lower and upper bounds of each growth parameter on the natural scale
  `[n_growth_pars x 2]` (default = `NULL`). Required under
  `growth_tv_link = "logit"`.

- growth_tv_sigma_spec:

  Whether the process error of the growth deviations is estimated
  (default = `"fix"`). Options: `"fix"` or `"est"`.

- growth_tv_spec:

  How the growth deviations are shared (default = `"est_all"`). Options:
  `"est_all"`, `"est_shared_r"`, `"est_shared_s"`, `"est_shared_r_s"`,
  or any of these with `pop`, as in `growth_spec`.

- growth_tv_type:

  How time-varying growth is applied (default = `"curve"`). Options:

  - `"curve"` (`0`): Size at age is read off each year's growth curve

  - `"cohort"` (`1`): Size at age follows each cohort, which grows by
    the increment implied by the current year's parameters. Selectivity
    at age reported past the last fitted year uses that year's size at
    age, while a projection uses its own

- growth_rw_init_sigma:

  Standard deviation for the first year of a random walk on a growth
  parameter (default = `5`).

- growth_semipar:

  Semi-parametric deviations in mean length at age, by year and age
  (default = `"none"`). Options:

  - `"none"` (`0`): Parametric growth only

  - `"iid"` (`1`): Independent

  - `"rw"` (`2`): Random walk over years within an age

  - `"3dmarg"` (`3`): 3D GMRF over age, year and cohort (marginal
    variance)

  - `"3dcond"` (`4`): 3D GMRF over age, year and cohort (conditional
    variance)

  - `"2dar1"` (`5`): AR1 over ages and years

  - `"dsem"`: From the DSEM in
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md),
    one series per age

- growth_semipar_spec:

  Whether the semi-parametric process error parameters are estimated
  (default = `"fix"`). Options: `"fix"` or `"est"`. Must be `"fix"`
  under `growth_semipar = "dsem"`.

- growth_semipar_ages:

  Ages where the semi-parametric deviations are estimated (default =
  `NULL`, all ages).

- growth_semipar_years:

  Calendar years where the semi-parametric deviations are estimated
  (default = `NULL`, all years). Projected years (`n_proj_yrs_devs`) are
  always estimated.

- LenBinMap:

  Mapping of modeled length bins to observed length bins
  `[n_lens x n_obs_lens]` (default = `NULL`, the bins are the same).
  Each row is the proportion of a modeled bin in each observed bin, and
  sums to one (or zero to drop that bin).

- CAAL_LenBinMap:

  Which modeled length bins each conditional age at length row covers, a
  0/1 matrix `[n_lens x n_caal_lens]` (default = `NULL`, one row per
  length bin). Rows need not sum to one.

- growth_A1:

  Reference age for `L1` (default = `NULL`).

- growth_A2:

  Reference age for `L2` (default = `NULL`). `"Linf"` makes `L2` the
  asymptotic length.

- growth_len_lower:

  Lower edges of the length bins (default = `NULL`).

- growth_L0:

  Length at age 0 (default = `NULL`, `growth_len_lower[1]`).

- growth_cv_type:

  How the CV of length at age is interpolated between `L1` and `L2`
  (default = `"len"`). Options: `"len"` (`0`, on mean length) or `"age"`
  (`1`, on age).

- growth_sd_type:

  Whether `CV1` and `CV2` are CVs or standard deviations (default =
  `"cv"`). Options: `"cv"` (`0`) or `"sd"` (`1`).

- growth_dist:

  Distribution of length at age (default = `"normal"`). Options:
  `"normal"` (`0`) or `"lognormal"` (`1`).

- growth_plus_group:

  Mean length of the plus group (default = `"mixture"`). Options:

  - `"curve"` (`0`): Read off the growth curve at the plus group age

  - `"mixture"` (`1`): Weighted mean over the ages in the plus group,
    assuming a decline of 0.2 per year

- waa_model:

  Source of weight at age (default = `"data"`). Options:

  - `"data"` (`0`): `WAA`, `WAA_fish` and `WAA_srv`

  - `"wt_len"` (`1`): From the size-age transition and \\W = a L^b\\
    (requires a growth model)

  Under `"wt_len"`, reference point and projection functions still read
  `data$WAA`, so the reported weight at age should be copied into `data`
  first.

- wt_len_pars:

  Weight-length parameters \\a\\ and \\b\\, a vector of two or an array
  `[n_pop x n_regions x n_sexes x 2]` (default = `NULL`). Required under
  `waa_model = "wt_len"`.

- M_spec:

  Whether natural mortality is estimated (default = `"est_ln_M"`).
  Options: `"est_ln_M"` (estimated by block) or `"fix"` (fixed at
  `Fixed_natmort`).

- M_popblk_spec:

  Blocks for `ln_M` across populations (default = `"constant"`), or a
  list of population indices in each block, e.g., `list(1, 2)`.

- M_ageblk_spec:

  Blocks for `ln_M` across ages (default = `"constant"`), or a list of
  age indices in each block, e.g., `list(1:5, 6:10)`.

- M_regionblk_spec:

  Blocks for `ln_M` across regions (default = `"constant"`), or a list
  of region indices in each block, e.g., `list(1:3, 4:5)`.

- M_yearblk_spec:

  Blocks for `ln_M` across years (default = `"constant"`), or a list of
  year indices in each block, e.g., `list(1:10, 11:30)`.

- M_seasblk_spec:

  Blocks for `ln_M` across seasons (default = `"constant"`), or a list
  of season indices in each block, e.g., `list(1:2, 3:4)`. Values are
  annual rates. Note that seasonal differences are only informed by
  within-year data, so the seasonal split should generally be fixed.

- M_sexblk_spec:

  Blocks for `ln_M` across sexes (default = `"constant"`), or a list of
  sex indices in each block, e.g., `list(1, 2)`.

- Fixed_natmort:

  Fixed natural mortality
  `[n_pop x n_regions x n_years x n_ages x n_sexes]`, or with `n_seas`
  between years and ages (default = `NULL`). Values are annual rates.
  Required when `M_spec = "fix"`.

- NAA_re:

  Process error model for the state-space numbers at age, for ages 2 and
  older (default = `"none"`). Options:

  - `"none"` (`0`): Deterministic numbers at age (state turned off)

  - `"iid"` (`1`): Independent

  - `"1dar1_a"` (`2`): AR1 over ages

  - `"1dar1_y"` (`3`): AR1 over years

  - `"2dar1"` (`4`): AR1 over ages and years

  - `"3dcond"` (`5`): 3D GMRF over age, year and cohort (conditional
    variance)

  - `"3dmarg"` (`6`): 3D GMRF over age, year and cohort (marginal
    variance)

  - `"dsem"`: From the DSEM in
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md),
    one series per age. `NAA_sigma_spec` must be `"fix"`

  With `n_proj_yrs_devs > 0` in
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
  the state also covers the projection years.

- NAA_re_ages:

  Ages where the state is estimated, a contiguous run of ages (not
  indices) (default = `NULL`, all ages but the first).

- NAA_re_years:

  Calendar years where the state is estimated, a contiguous run (default
  = `NULL`, all years but the first).

- NAA_re_seasons:

  Seasons where the state is estimated (default = `"annual"`). Options:
  `"annual"` (season 1 only), `"all"`, or a vector of season indices.
  Correlations are shared across seasons, and only the standard
  deviation can differ by season (`NAA_sigma_seasblk_spec`).

- NAA_re_season:

  Correlation of the state across seasons (default = `"iid"`). Options:
  `"iid"` (`0`) or `"us"` (`1`, unstructured). `"us"` requires more than
  one season in `NAA_re_seasons`.

- NAA_re_season_spec:

  How the season correlations are shared, same options as
  `NAA_re_region_spec` (default = `"est_all"`).

- NAA_re_where:

  Where the state is estimated `[n_pop x n_regions]`, with `1` where it
  is estimated and `0` where a population is never in that region
  (default = `NULL`, everywhere). Cells with `0` require the region and
  population correlations to be `"iid"`.

- NAA_pe_spec:

  How the age, year and cohort correlations of the state are shared
  (default = `"est_all"`, by population, region and sex). Options:
  `"est_all"`, `"fix"`, or `"est_shared_"` followed by the dimensions
  shared across, from `p` (population), `r` (region) and `s` (sex) in
  that order and joined by underscores (e.g., `"est_shared_p_r_s"`).

- NAA_sigma_spec:

  Whether the state process error standard deviations `ln_sigmaNAA` are
  estimated (default = `"est"`). Options: `"est"` or `"fix"`.

- NAA_re_region:

  Correlation of the state across regions (default = `"iid"`). Options:
  `"iid"` (`0`) or `"us"` (`1`, unstructured).

- NAA_re_region_spec:

  How the region correlations are shared (default = `"est_all"`, by
  population and sex). Options: `"est_all"`, `"est_shared_p"`,
  `"est_shared_s"`, `"est_shared_p_s"` or `"fix"`.

- NAA_re_pop:

  Correlation of the state across populations (default = `"iid"`).
  Options: `"iid"` (`0`) or `"us"` (`1`, unstructured).

- NAA_re_sex:

  Correlation of the state across sexes (default = `"iid"`). Options:
  `"iid"` (`0`) or `"us"` (`1`, unstructured).

- NAA_sigma_popblk_spec:

  Blocks for `ln_sigmaNAA` across populations (default = `"constant"`),
  or a list of indices as in `M_popblk_spec`.

- NAA_sigma_regionblk_spec:

  Blocks for `ln_sigmaNAA` across regions (default = `"constant"`), or a
  list of indices as in `M_regionblk_spec`.

- NAA_sigma_yearblk_spec:

  Blocks for `ln_sigmaNAA` across years (default = `"constant"`), or a
  list of indices as in `M_yearblk_spec`. Only `NAA_re = "iid"` allows
  more than one block.

- NAA_sigma_seasblk_spec:

  Blocks for `ln_sigmaNAA` across seasons (default = `"constant"`), or a
  list of indices as in `M_seasblk_spec`. Not allowed with
  `NAA_re_season = "us"`.

- NAA_sigma_ageblk_spec:

  Blocks for `ln_sigmaNAA` across ages (default = `"constant"`), or a
  list of indices as in `M_ageblk_spec`. Only `NAA_re = "iid"` allows
  more than one block.

- NAA_sigma_sexblk_spec:

  Blocks for `ln_sigmaNAA` across sexes (default = `"constant"`), or a
  list of indices as in `M_sexblk_spec`.

- ...:

  Optional starting values: `ln_M`
  `[n_popblks x n_regionblks x n_yearblks x n_seasblks x n_ageblks x n_sexblks]`
  (default = `log(0.5)`), `ln_growth_pars`
  `[n_pop x n_regions x n_sexes x n_growth_pars]` on the log scale in
  the order `L1`, `L2`, `K`, `CV1`, `CV2`, `rho`, `growth_pe_pars`
  `[n_pop x n_regions x max(4, n_ages, n_growth_pars) x n_sexes x 2]`,
  `ln_NAA`, `NAA_pe_pars`, and the state correlations
  `NAA_region_corr_pars`, `NAA_season_corr_pars`, `NAA_pop_corr_pars`
  and `NAA_sex_corr_pars`. The default growth parameters span the length
  bins with `K = 0.15` and CVs of 0.1, so starting values should be
  supplied for growth.

## Value

Updated `input_list` with biological data, parameters and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
