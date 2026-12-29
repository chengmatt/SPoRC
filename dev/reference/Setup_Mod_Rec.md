# Set up recruitment dynamics for the estimation model Set up recruitment dynamics for the estimation model

Sets up the stock-recruitment relationship, recruitment deviations,
sigmaR, the initial age structure, and the regional and seasonal
apportionment of recruitment. Call after
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md)
and
[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

## Usage

``` r
Setup_Mod_Rec(
  input_list,
  rec_model,
  rec_dd = "global",
  rec_lag = 1,
  SR_ref_yr = 1,
  Use_h_prior = 0,
  h_prior = NULL,
  rec_region_prop_spec = NULL,
  use_rec_region_prop_prior = 0,
  rec_region_prop_prior = NULL,
  rec_seas_prop_spec = "fix",
  use_rec_seas_prop_prior = 0,
  rec_seas_prop_prior = NULL,
  use_fixed_rec_seas_prop = 1,
  fixed_rec_seas_prop = {
     rec_seas_prop = array(0, dim = c(input_list$data$n_pop,
    input_list$data$n_seas))
rec_seas_prop[, 1] <- 1
     rec_seas_prop
 },
  rec_seas_prop_model = "none",
  rec_seas_prop_devs_spec = "est_all",
  rec_seas_prop_dev_yrs = NULL,
  sigma_rec_seas_prop_spec = "est_shared_pop_seas",
  rec_seas_prop_rho_spec = "est_shared_pop_seas",
  rec_settle_frac = NULL,
  rec_pop_prop = NULL,
  rec_pop_prop_spec = "fix",
  use_rec_pop_prop_prior = 0,
  rec_pop_prop_prior = NULL,
  rec_pop_prop_model = "none",
  rec_pop_prop_dev_pops = NULL,
  rec_pop_prop_dev_yrs = NULL,
  sigma_rec_pop_prop_spec = "est_shared_pop",
  rec_pop_prop_rho_spec = "est_shared_pop",
  do_rec_bias_ramp = 0,
  bias_year = NULL,
  max_bias_ramp_fct = 1,
  sigmaR_switch = 1,
  dont_est_recdev_last = 0,
  dont_pen_recdev_first = 0,
  init_age_strc = 2,
  InitDevs_type = NULL,
  InitDevs_ages = NULL,
  Use_InitDevs_pen = NULL,
  equil_init_age_strc = 1,
  init_F_prop = array(0, dim = c(input_list$data$n_regions, input_list$data$n_seas,
    input_list$data$n_fish_fleets)),
  init_F_form = "prop",
  init_F_spec = "fix",
  sigmaR_spec = "est_all",
  InitDevs_spec = NULL,
  InitDevs_sex_spec = "est_shared_s",
  RecDevs_spec = NULL,
  RecDevs_model = "iid",
  RecDevs_rho_spec = "fix",
  RecDevs_rw_init_sigma = 5,
  RecDevs_pen_center = "fixed",
  Use_rec_level_pen = 0,
  rec_level_pen_sigma = 1,
  rec_level_pen_center = "own_mean",
  rec_level_pen_yrs = NULL,
  Use_init_sex_pen = 0,
  init_sex_pen_sigma = 1,
  sr_penalty = "none",
  sr_pen_sigma = 1,
  sr_pen_yrs = NULL,
  sr_R0_spec = "shared",
  InitDevs_pen_center = "fixed",
  h_spec = NULL,
  sgl_seas_spawning_movement = NULL,
  use_spawning_movement = NULL,
  t_spawn = 0,
  stray_rate_spec = "fix",
  stray_rate_blocks = paste0("none_Pop_", seq_len(input_list$data$n_pop)),
  use_fixed_stray_rate = if (stray_rate_spec != "fix") 0 else 1,
  fixed_stray_rate = array(0, dim = c(input_list$data$n_pop,
    length(input_list$data$years))),
  use_stray_rate_prior = 0,
  stray_rate_prior = NULL,
  spawn_seas = 1,
  sexratio_spec = "fix",
  sexratio_blocks = {
     grid <- expand.grid(region = 1:input_list$data$n_regions, pop
    = 1:input_list$data$n_pop)
     blks <- paste0("none_Pop_", grid$pop, "_Region_",
    grid$region)
     blks
 },
  use_rinit = 0,
  init_age_devs_shared = NULL,
  R0_blocks = NULL,
  R0_ref_block = 1,
  use_r0_prior = 0,
  r0_prior = NULL,
  Use_rinit_pen = 0,
  rinit_pen_sd = 1,
  ...,
  ln_global_R0_spec = "est"
)
```

## Arguments

- input_list:

  Input list from
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
  with `$data`, `$par` and `$map`.

- rec_model:

  Stock-recruitment relationship (required). Options:

  - `"mean_rec"` (`0`): Mean recruitment, no stock-recruitment
    relationship (steepness is not estimated)

  - `"bh_rec"` (`1`): Beverton-Holt

  - `"ricker_rec"` (`2`): Ricker

  Steepness is not interchangeable between Beverton-Holt and Ricker, see
  [`Get_Det_Recruitment`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Det_Recruitment.md).

- rec_dd:

  Recruitment density dependence (default = `"global"`). Options:

  - `"local"` (`0`): One stock-recruitment relationship per population

  - `"global"` (`1`): One stock-recruitment relationship pooled across
    regions, and across populations when `n_pop > 1`, which needs
    `rec_pop_prop`, one steepness and no straying. `h_spec` must then be
    shared or fixed, and when `n_regions > 1`, `RecDevs_spec` and
    `InitDevs_spec` must be `NULL` or shared

- rec_lag:

  Lag in years between spawning and recruitment (default = `1`). `0`
  gives age-0 recruitment from the same year's spawning biomass, so
  recruits can only enter in `spawn_seas` or later.

- SR_ref_yr:

  Year index whose weight, maturity, natural mortality, movement, stray
  rate, sex ratio and initial F are used for unfished spawning biomass
  per recruit and `S0` (default = `1`). `R0` always uses its own year.
  Projections and MSY reference points follow the same curve. Ignored
  under `rec_model = "mean_rec"`.

- Use_h_prior:

  Whether priors are used on steepness (default = `0`). Options: `0`
  (no) or `1` (yes).

- h_prior:

  Data frame of steepness priors with columns `pop`, `region`, `mu` and
  `sd` (default = `NULL`). The prior is a beta distribution scaled
  between optional columns `lb` and `ub` (default 0.2 and 1).

- rec_region_prop_spec:

  How recruitment is apportioned to regions (default = `NULL`). Options:

  - `NULL`: All proportions estimated

  - `"no_dispersal"`: All recruits enter their natal region (requires
    `n_regions > 1`)

- use_rec_region_prop_prior:

  Whether Dirichlet priors are used on the regional proportions of
  recruitment (default = `0`). Not valid when `n_regions = 1`.

- rec_region_prop_prior:

  Data frame of Dirichlet priors with columns `pop` and `alpha`, where
  `alpha` is a list column of vectors of length `n_regions` (default =
  `NULL`).

- rec_seas_prop_spec:

  How the seasonal proportions of recruitment are estimated (default =
  `"fix"`). Options:

  - `NULL`: Estimated by population and season

  - `"est_shared_pop"`: By season, shared across populations

  - `"fix"`: Fixed at `fixed_rec_seas_prop`

- use_rec_seas_prop_prior:

  Whether Dirichlet priors are used on the seasonal proportions of
  recruitment (default = `0`). Not valid when `n_seas = 1`.

- rec_seas_prop_prior:

  Data frame of Dirichlet priors with columns `pop` and `alpha` (default
  = `NULL`).

- use_fixed_rec_seas_prop:

  Whether `fixed_rec_seas_prop` is used (default = `1`). Set to `0` with
  a warning when `rec_seas_prop_spec` estimates the proportions.

- fixed_rec_seas_prop:

  Fixed proportion of annual recruitment in each season
  `[n_pop x n_seas]`, or in each year and season
  `[n_pop x n_years x n_seas]` (default = all in season 1). Must be zero
  before `spawn_seas` when `rec_lag = 0`.

- rec_seas_prop_model:

  Yearly deviations on the seasonal proportions (default = `"none"`). A
  season's proportion is multiplied by \\\exp(\epsilon)\\, then the
  proportions are divided by their sum, with no deviation for the first
  season with recruits. The initial age structure uses the first year,
  unfished spawning biomass uses `SR_ref_yr`, and projections and
  reference points average the years they average the biologicals over.
  Options:

  - `"none"` (`1`): No deviations

  - `"iid"` (`2`): Independent across years

  - `"rw"` (`3`): Random walk, starting from zero

  - `"ar1"` (`4`): First-order autoregressive

  The deviations are `rec_seas_prop_devs`
  `[n_pop x n_years x (n_seas - 1)]`, which can be integrated out as
  random effects.

- rec_seas_prop_devs_spec:

  How those deviations are shared (default = `"est_all"`). Options:
  `"est_all"` (by population and season) or `"est_shared_pop"` (by
  season, shared across populations).

- rec_seas_prop_dev_yrs:

  Year indices with a deviation (default = `NULL`, every year). Other
  years are fixed at zero.

- sigma_rec_seas_prop_spec:

  How the standard deviation of those deviations
  (`ln_sigma_rec_seas_prop`, `[n_pop x (n_seas - 1)]`) is estimated
  (default = `"est_shared_pop_seas"`). Options: `"est_all"`,
  `"est_shared_pop"`, `"est_shared_seas"`, `"est_shared_pop_seas"` or
  `"fix"` (at its starting value, `log(0.1)` by default).

- rec_seas_prop_rho_spec:

  How the AR1 correlation of those deviations (`rec_seas_prop_rho`) is
  estimated, with the options of `sigma_rec_seas_prop_spec` (default =
  `"est_shared_pop_seas"`).

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]`, at least 0 and below 1 (default = `NULL`, the
  start of every season). Recruits still enter at the start of the
  season, scaled up by the natural mortality before they settle, so they
  can be caught, and counted by a survey, before then. Growth from
  settlement is set by `growth_settle_time` in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md).

- rec_pop_prop:

  Proportion of the recruits in each population `[n_pop]`, above 0 and
  summing to 1 (default = `NULL`). Required with several populations
  under `rec_dd = "global"`, where they are one stock with one
  stock-recruitment curve (e.g., fish that settle at different times of
  year and grow from then on). `ln_global_R0` is then the total over
  populations.

- rec_pop_prop_spec:

  Whether those proportions are estimated (default = `"fix"`). Options:
  `"fix"` or `"est"`, which starts them at `rec_pop_prop`. Estimated on
  the multinomial logit scale as `rec_pop_prop_pars` `[n_pop - 1]`,
  relative to the first population.

- use_rec_pop_prop_prior:

  Whether a Dirichlet prior is used on the proportions (default = `0`).
  Options: `0` (no) or `1` (yes).

- rec_pop_prop_prior:

  Concentration of that prior for each population `[n_pop]` (default =
  `NULL`).

- rec_pop_prop_model:

  Yearly deviations on the population proportions (default = `"none"`).
  A population's proportion is multiplied by \\\exp(\epsilon)\\, then
  the proportions are divided by their sum, with no deviation for the
  first population. They change which population the recruits go to and
  not the total, so `RecDevs_spec` must be `"est_shared_pop_r"` (one
  total deviation) or `"fix"`. The initial age structure, unfished
  spawning biomass and the stock-recruitment curve use `rec_pop_prop`.
  Projections and MSY reference points split recruits by the mean over
  the years they average the biologicals over. Options:

  - `"none"` (`1`): No deviations

  - `"iid"` (`2`): Independent across years

  - `"rw"` (`3`): Random walk, starting from zero

  - `"ar1"` (`4`): First-order autoregressive

  The deviations are `rec_pop_prop_devs` `[(n_pop - 1) x n_years]`,
  which can be integrated out as random effects.

- rec_pop_prop_dev_pops:

  Populations with those deviations, which cannot include the first
  (default = `NULL`, every one after it).

- rec_pop_prop_dev_yrs:

  Year indices with a deviation (default = `NULL`, every year). Other
  years are fixed at zero.

- sigma_rec_pop_prop_spec:

  How the standard deviation of those deviations
  (`ln_sigma_rec_pop_prop`, `[n_pop - 1]`) is estimated (default =
  `"est_shared_pop"`). Options: `"est_all"` (by population),
  `"est_shared_pop"` or `"fix"` (at its starting value, `log(0.1)` by
  default).

- rec_pop_prop_rho_spec:

  How the AR1 correlation of those deviations (`rec_pop_prop_rho`) is
  estimated, with the options of `sigma_rec_pop_prop_spec` (default =
  `"est_shared_pop"`).

- do_rec_bias_ramp:

  Whether a bias ramp is used for the recruitment deviations (default =
  `0`). Options:

  - `0`: Full bias correction in every year

  - `1`: Bias ramp following Methot and Taylor (2011), set by
    `bias_year`

- bias_year:

  The four breakpoints of the bias ramp (default = `NULL`). Required
  when `do_rec_bias_ramp = 1`:

  - Element 1: Start of the ascending ramp (no correction before it)

  - Element 2: Start of full bias correction

  - Element 3: Start of the descending ramp

  - Element 4: End of the descending ramp (no correction from here on)

  Note that these are indices of the recruitment deviations, not
  calendar years.

- max_bias_ramp_fct:

  Maximum bias correction of the ramp, between 0 and 1 (default = `1`).

- sigmaR_switch:

  Year index where sigmaR switches from the early to the late value
  (default = `1`, one value for all years).

- dont_est_recdev_last:

  Number of terminal years where recruitment deviations are not
  estimated (default = `0`). Set to `0` with a warning when
  `n_proj_yrs_devs > 0`, which changes the fit, and not allowed under
  `RecDevs_model = "dsem"`.

- dont_pen_recdev_first:

  Number of leading years where recruitment deviations are estimated but
  not penalized (default = `0`).

- init_age_strc:

  How the equilibrium initial age structure is solved (default = `2`).
  Options:

  - `"iterative"` (`0`): Iterates forward to approximate equilibrium

  - `"scalar_no_move"` (`1`): Scalar geometric series, no movement

  - `"matrix"` (`2`): Matrix geometric series with movement

  - `"scalar_plus_only"` (`3`): Movement below the plus group, scalar
    geometric series for the plus group

  Not used under `InitDevs_type = "free"`. The older `"free"` (`4`) is
  still accepted. With the new arguments it is `InitDevs_type = "free"`,
  and on its own it is read with `equil_init_age_strc` as before.

- InitDevs_type:

  How the initial abundance is estimated (default = `NULL`, `"devs"`).
  Options:

  - `"equil"` (`0`): Not estimated, the initial age structure is at
    equilibrium

  - `"devs"` (`1`): Estimated as log deviations (`ln_InitDevs`) from the
    equilibrium

  - `"free"` (`2`): Estimated as free parameters, with no equilibrium.
    `ln_InitDevs` are the initial log numbers at age for ages 2 and
    older, split by sex ratio

- InitDevs_ages:

  Which ages have an initial deviation (default = `NULL`, `"no_plus"`
  under `"devs"` and `"all"` under `"free"`). Options:

  - `"all"`: Every age from 2 up, including the plus group

  - `"no_plus"`: Every age from 2 up except the plus group, which
    follows the equilibrium. Not allowed under `"free"`

  - An integer vector of length `n_ages - 1` (shared ages): ages with
    the same value share one parameter, and `NA` fixes an age at zero,
    e.g. `c(1:42, rep(42, 9))`. `NA` is not allowed under `"free"`

  Not used under `"equil"`.

- Use_InitDevs_pen:

  Whether the initial deviations are penalized, as normal deviations
  with the early `sigmaR` (default = `NULL`, `1` under `"devs"` and `0`
  under `"free"`). Options: `0` (no) or `1` (yes). A shared age is
  penalized once, at its first age. Under `"free"` the penalty acts as a
  prior on initial abundance, so we would pair it with
  `InitDevs_pen_center = "own_mean"`.

- equil_init_age_strc:

  Older form of `InitDevs_type`, `InitDevs_ages` and `Use_InitDevs_pen`,
  read only when none of those three are given (default = `1`). Options:

  - `"equil"` (`0`): `InitDevs_type = "equil"`

  - `"stoch_no_plus"` (`1`): `"devs"` with `InitDevs_ages = "no_plus"`

  - `"stoch_all"` (`2`): `"devs"` with `InitDevs_ages = "all"`

  - `"stoch_shared_ages"` (`3`): `"devs"` with the shared ages in
    `init_age_devs_shared`

  - `"stoch_all_no_pen"` (`4`): `"devs"` with `"all"` and
    `Use_InitDevs_pen = 0`

  With `init_age_strc = "free"`, `"stoch_all_no_pen"` is
  `InitDevs_type = "free"`, and `"equil"` or `"stoch_no_plus"` fix every
  initial age or the plus group at one fish.

- init_F_prop:

  Initial fishing mortality as a proportion of mean F
  `[n_regions x n_seas x n_fish_fleets]` (default = `0`). Non-zero
  values must be below one, require `init_F_form = "prop"`, and are
  converted to `init_F_par = qlogis(init_F_prop)`. Ignored when
  `init_F_par` is supplied.

- init_F_form:

  How `init_F_par` is defined (default = `"prop"`). Options:

  - `"prop"`: Proportion of mean F,
    `plogis(init_F_par) * exp(ln_F_mean)`

  - `"abs"`: Absolute, `exp(init_F_par)`, independent of `ln_F_mean`

- init_F_spec:

  Whether `init_F_par` is estimated (default = `"fix"`). Options:
  `"fix"` or `"est"`. `"est"` requires a starting value for `init_F_par`
  `[n_regions x n_seas x n_fish_fleets]`, passed through `...`, and is
  not allowed under `InitDevs_type = "free"`.

- sigmaR_spec:

  How `ln_sigmaR` `[2 x n_pop x n_regions]` is estimated (default =
  `"est_all"`). Index 1 is the initial period and index 2 the annual
  period. Options:

  - `"est_all"`: Estimated by period, population and region

  - `"est_shared_r"`: Estimated by period and population, shared across
    regions

  - `"est_shared_all"`: One value shared across periods, populations and
    regions

  - `"fix_early_est_late"`: Initial period fixed at its starting value,
    annual period estimated by population and region

  - `"fix"`: Fixed at the starting values

- InitDevs_spec:

  How `ln_InitDevs` `[n_pop x n_regions x (n_ages - 1) x n_sexes]` is
  shared across populations and regions (default = `NULL`). Options:

  - `NULL`: Estimated by population and region. Not allowed when
    `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`

  - `"est_shared_r"`: One set per population, shared across its regions

  - `"est_shared_pop_r"`: One set shared across populations and regions

  - `"fix"`: Fixed at the starting values (zero unless `ln_InitDevs` is
    supplied through `...`). Not allowed when `rec_dd = "global"` and
    `n_regions > 1`

  Not used under `InitDevs_type = "equil"`.

- InitDevs_sex_spec:

  How initial age deviations are shared across sexes (default =
  `"est_shared_s"`). Options:

  - `"est_shared_s"`: One curve shared by all sexes

  - `"est_all"`: One curve per sex (requires `n_sexes > 1`)

- RecDevs_spec:

  How `ln_RecDevs` `[n_pop x n_regions x n_years]` is estimated (default
  = `NULL`). Options:

  - `NULL`: Estimated by population, region and year. Not allowed when
    `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`

  - `"est_shared_r"`: One series per population, shared across its
    regions

  - `"est_shared_pop_r"`: One series shared across populations and
    regions

  - `"fix"`: Fixed at the starting values (zero unless `ln_RecDevs` is
    supplied through `...`). Not allowed when `rec_dd = "global"` and
    `n_regions > 1`

- RecDevs_model:

  Process error model for the recruitment deviations (default =
  `"iid"`). Options:

  - `"iid"` (`1`): Independent

  - `"rw"` (`2`): Random walk, with the first year set by
    `RecDevs_rw_init_sigma`

  - `"ar1"` (`3`): AR1 with correlation `RecDevs_rho`

  - `"dsem"`: From the DSEM in
    [`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md).
    Requires `sigmaR_spec = "fix"` and no bias ramp

  `"rw"` and `"ar1"` cannot be used with `do_rec_bias_ramp = 1` or
  `RecDevs_pen_center = "own_mean"`.

- RecDevs_rho_spec:

  How `RecDevs_rho` `[n_pop x n_regions]` is estimated (default =
  `"fix"`). Only used under `RecDevs_model = "ar1"`. Options:

  - `"est_all"`: Estimated by population and region

  - `"est_shared_pop"`, `"est_shared_r"`, `"est_shared_pop_r"`: Shared
    across populations, regions, or both

  - `"fix"`: Fixed at the starting values

- RecDevs_rw_init_sigma:

  Standard deviation for the first year of a random walk (default =
  `5`). `NA` starts the walk at zero. Only used under
  `RecDevs_model = "rw"`.

- RecDevs_pen_center:

  Center of the recruitment deviation penalty (default = `"fixed"`).
  Options:

  - `"fixed"`: Zero, or the bias correction \\-\sigma_R^2/2\\

  - `"own_mean"`: The mean of the estimated deviations. Cannot be used
    with `do_rec_bias_ramp = 1`

- Use_rec_level_pen:

  Whether the log recruitment series is penalized, on top of the
  deviation penalty (default = `0`). Options: `0` (no) or `1` (yes).

- rec_level_pen_sigma:

  Standard deviation of the recruitment level penalty (default = `1`).

- rec_level_pen_center:

  Center of the recruitment level penalty (default = `"own_mean"`).
  Options: `"own_mean"` (the mean of the log recruitment series) or
  `"fixed"` (zero).

- rec_level_pen_yrs:

  Calendar years the recruitment level penalty applies to (default =
  `NULL`, all years).

- Use_init_sex_pen:

  Whether the initial age deviations of each later sex are penalized
  toward those of the first sex (default = `0`). Requires `n_sexes > 1`
  and `InitDevs_sex_spec = "est_all"`.

- init_sex_pen_sigma:

  Standard deviation of the initial sex penalty (default = `1`).

- sr_penalty:

  Stock-recruitment curve fit as a penalty on recruitment, without
  generating recruitment (default = `"none"`). Options: `"none"`, `"bh"`
  or `"ricker"`. Only valid under `rec_model = "mean_rec"`.

- sr_pen_sigma:

  Standard deviation of the stock-recruitment penalty (default = `1`).

- sr_pen_yrs:

  Calendar years the stock-recruitment penalty applies to (default =
  `NULL`, all years after the first `rec_lag` years).

- sr_R0_spec:

  Where the scale of the stock-recruitment penalty curve comes from
  (default = `"shared"`). Options:

  - `"shared"`: `ln_global_R0`

  - `"est"`: Its own parameter, `ln_sr_R0`

  - `"rinit"`: `ln_rinit` (requires `use_rinit = 1`)

- InitDevs_pen_center:

  Center of the initial age deviation penalty (default = `"fixed"`).
  Options: `"fixed"` (zero, or the bias correction) or `"own_mean"` (the
  mean of the estimated deviations).

- h_spec:

  How `steepness_h` `[n_pop x n_regions]` is estimated (default =
  `NULL`). Steepness is on the logit scale, bounded between 0.2 and 1.
  Ignored under `rec_model = "mean_rec"`, unless `sr_penalty` is used.
  Options:

  - `NULL`: Estimated by population when `n_pop > 1`, or by region when
    `n_pop = 1`. Not allowed under `rec_dd = "global"`

  - `"est_shared_r"`: One value per population, shared across regions.
    Not allowed when `rec_dd = "global"` and `n_pop > 1`

  - `"est_shared_pop_r"`: One value shared across populations and
    regions

  - `"fix"`: Fixed at the starting values

- sgl_seas_spawning_movement:

  Spawning movement
  `[n_pop x n_regions x n_regions x n_years x n_ages x n_sexes]`, where
  the proportions leaving a region sum to one over the regions they
  arrive in (default = `NULL`, complete natal homing). Used when
  `use_spawning_movement` turns it on.

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement` is applied when spawning biomass
  is counted, with more than one population (default = `NULL`).

  `NULL`

  :   On in a single-season model and off in a seasonal one, where fish
      reach their natal region through the movement matrices.

  `1` or `TRUE`

  :   On. In a seasonal model it applies in `spawn_seas`, so a
      population counts its fish in several regions toward the spawning
      biomass at its natal region while they stay where they are,
      exposed to that region's fleets.

  `0` or `FALSE`

  :   Off. Fish spawn where they are.

  Under `move_timing = 0` fish are counted in the spawning region before
  the mortality up to `t_spawn`, which then takes that region's rates;
  under `1` and `2` after it. Must be `0` or `NULL` when `n_pop = 1`,
  where `rec_dd = "global"` sums spawning biomass over regions instead.

- t_spawn:

  Fraction of `spawn_seas` elapsed before spawning (default = `0`). `0`
  spawns before any mortality and `1` after all of it.

- stray_rate_spec:

  How `stray_rate_pars` `[n_pop x max_stray_blocks]` is estimated, on
  the logit scale (default = `"fix"`). Ignored when
  `use_fixed_stray_rate = 1` or `n_pop = 1`. Options:

  - `"est_all"`: Estimated by population and block

  - `"est_shared_pop"`: Estimated by block, shared across populations
    (requires the same blocks for every population)

  - `"fix"`: Fixed at the starting values

- stray_rate_blocks:

  Time blocks for stray rates, one per population (default = one block
  each). Specified as `"none_Pop_x"` or `"Block_k_Year_a-b_Pop_x"`,
  where `"terminal"` can be used as the end year.

- use_fixed_stray_rate:

  Whether stray rates come from `fixed_stray_rate` (default = `1` when
  `stray_rate_spec = "fix"`, else `0`).

- fixed_stray_rate:

  Fixed stray rates `[n_pop x n_years]`, between 0 and 1 (default =
  `0`).

- use_stray_rate_prior:

  Whether beta priors are used on stray rates (default = `0`). Requires
  `n_pop > 1` and `use_fixed_stray_rate = 0`. Note that stray rates are
  generally not identifiable from fisheries data alone, so a prior
  should be used when they are estimated.

- stray_rate_prior:

  Data frame of stray rate priors with columns `pop`, `block`, `mu`
  (between 0 and 1) and `sd` (default = `NULL`).

- spawn_seas:

  Season in which spawning occurs (default = `1`).

- sexratio_spec:

  How `sexratio_pars` `[n_pop x n_regions x n_blocks]` is estimated, on
  the logit scale (default = `"fix"`). Must be `"fix"` when
  `n_sexes = 1`. Options:

  - `"est_all"`: Estimated by population, region and block. Not allowed
    when `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`

  - `"est_shared_r"`: Estimated by population and block, shared across
    regions

  - `"est_shared_pop_r"`: Estimated by block, shared across populations
    and regions (requires the same blocks for every population and
    region)

  - `"fix"`: Fixed at the starting values (a sex ratio of 0.5 by
    default)

- sexratio_blocks:

  Time blocks for the sex ratio, one per population and region (default
  = one block each). Specified as `"none_Pop_x_Region_x"` or
  `"Block_k_Year_a-b_Pop_x_Region_x"`, where `"terminal"` can be used as
  the end year.

- use_rinit:

  Whether a separate initial recruitment `ln_rinit` is estimated for the
  initial age structure (default = `0`, `ln_global_R0` is used).

- init_age_devs_shared:

  Older form of shared ages in `InitDevs_ages`, an integer vector of
  length `n_ages - 1` (default = `NULL`). Required under
  `equil_init_age_strc = "stoch_shared_ages"`.

- R0_blocks:

  Time blocks for `R0`, one per population (default = `NULL`, one
  block). Specified as `"none_Pop_p"` or `"Block_b_Year_a-e_Pop_p"` with
  year indices, where `"terminal"` can be used as the end year. Under a
  stock-recruitment relationship, `S0` changes at each block.

- R0_ref_block:

  Block whose `R0` is used where a single value is needed, such as the
  initial age structure, the `R0` prior, the `ln_rinit` penalty, and the
  stock-recruitment curve of the MSY reference points and projections
  (default = `1`).

- use_r0_prior:

  Whether a lognormal prior is used on `R0` (default = `0`).

- r0_prior:

  Data frame of `R0` priors with columns `pop`, `mu` (natural scale) and
  `sd` (log scale) (default = `NULL`). Required when `use_r0_prior = 1`.

- Use_rinit_pen:

  Whether \\\log(R\_{init} / R_0)\\ is penalized (default = `0`).
  Requires `use_rinit = 1`.

- rinit_pen_sd:

  Standard deviation of the `ln_rinit` penalty on the log scale (default
  = `1`).

- ...:

  Optional starting values: `ln_global_R0` `[n_pop x n_R0_blocks]`,
  `ln_sr_R0` `[n_pop]`, `ln_rinit` `[n_pop]`, `rec_region_prop_pars`
  `[n_pop x (n_regions - 1)]`, `rec_seas_prop_pars`
  `[n_pop x (n_seas - 1)]`, `steepness_h` `[n_pop x n_regions]`,
  `ln_InitDevs` `[n_pop x n_regions x (n_ages - 1) x n_sexes]`,
  `ln_RecDevs` `[n_pop x n_regions x n_years]`, `ln_sigmaR`
  `[2 x n_pop x n_regions]`, `sexratio_pars`
  `[n_pop x n_regions x n_blocks]`, `RecDevs_rho` `[n_pop x n_regions]`,
  `stray_rate_pars` `[n_pop x max_stray_blocks]` and `init_F_par`
  `[n_regions x n_seas x n_fish_fleets]`.

- ln_global_R0_spec:

  Whether `ln_global_R0` is estimated (default = `"est"`). Options:
  `"est"` or `"fix"`. Under `rec_model = "mean_rec"`, a random walk with
  `dont_pen_recdev_first >= 1` is only allowed when `ln_global_R0` is
  fixed.

## Value

Updated `input_list` with recruitment data, parameters and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
