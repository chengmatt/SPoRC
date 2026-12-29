# Set up recruitment dynamics for the operating model

Sets up the stock-recruitment relationship, unfished recruitment,
steepness, sex ratio, recruitment and initial age deviations, seasonal
apportionment of recruitment, spawn timing and the initial age structure
for simulation. Call after
[`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

## Usage

``` r
Setup_Sim_Rec(
  sim_list,
  do_recruits_move = 0,
  sexratio_input = array(if (sim_list$n_sexes == 1) 1 else 0.5, dim = c(sim_list$n_pop,
    sim_list$n_regions, sim_list$n_yrs, sim_list$n_sexes, sim_list$n_sims)),
  R0_input = array(15, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_sims)),
  rinit_input = array(15, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_sims)),
  h_input = array(0.8, dim = c(sim_list$n_pop, sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_sims)),
  stray_rate_input = array(0, dim = c(sim_list$n_pop, sim_list$n_yrs, sim_list$n_sims)),
  sgl_seas_spawning_movement_input = NULL,
  use_spawning_movement = NULL,
  ln_sigmaR = array(log(1), dim = c(2, sim_list$n_pop, sim_list$n_regions)),
  rec_seas_prop_input = {
     rec_seas_prop = array(0, dim = c(sim_list$n_pop,
    sim_list$n_seas, sim_list$n_sims))
rec_seas_prop[, 1, ] <- 1
     rec_seas_prop

    },
  recruitment_opt = "bh_rec",
  rec_dd = "global",
  init_dd = "global",
  use_rinit = 0,
  init_age_strc = 2,
  InitDevs_type = NULL,
  InitDevs_ages = NULL,
  spawn_seas = 1,
  t_spawn = 0,
  rec_lag = 1,
  SR_ref_yr = 1,
  Rec_input = NULL,
  ln_InitDevs_input = NULL,
  ln_RecDevs_input = NULL,
  InitDevs_sex_spec = "est_shared_s",
  RecDevs_model = "iid",
  RecDevs_rho = array(0, dim = c(sim_list$n_pop, sim_list$n_regions)),
  sigmaR_switch = 1,
  rec_seas_prop_model = "none",
  sigma_rec_seas_prop = 0,
  rec_seas_prop_rho = 0,
  rec_seas_prop_devs_input = NULL,
  rec_pop_prop_model = "none",
  sigma_rec_pop_prop = 0,
  rec_pop_prop_rho = 0,
  rec_pop_prop_devs_input = NULL,
  rec_settle_frac = NULL
)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

- do_recruits_move:

  Whether recruits move (default = `0`). Options:

  - `0`: Movement starts at age 2

  - `1`: Movement starts at age 1 (recruits move)

- sexratio_input:

  Proportion of recruits by sex
  `[n_pop x n_regions x n_yrs x n_sexes x n_sims]` (default = `1` for
  one sex, `0.5` for each of two sexes).

- R0_input:

  Unfished recruitment `[n_pop x n_regions x n_yrs x n_sims]` (default =
  `15`).

- rinit_input:

  Equilibrium recruitment used for the initial age structure
  `[n_pop x n_regions x n_sims]` (default = `15`). Only used when
  `use_rinit = 1`.

- h_input:

  Steepness `[n_pop x n_regions x n_yrs x n_sims]`, between 0.2 and 1
  (default = `0.8`).

- stray_rate_input:

  Proportion of fish straying from their natal region at spawning
  `[n_pop x n_yrs x n_sims]` (default = `0`).

- sgl_seas_spawning_movement_input:

  Spawning movement
  `[n_pop x n_regions x n_regions x n_yrs x n_ages x n_sexes x n_sims]`,
  where the proportions leaving a region sum to one over the regions
  they arrive in (default = `NULL`, complete natal homing). Used when
  `use_spawning_movement` turns it on.

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement_input` is applied when spawning
  biomass is counted, with more than one population (default = `NULL`,
  on in a single-season model and off in a seasonal one). `1` or `TRUE`
  applies it in `spawn_seas`, `0` or `FALSE` turns it off. Same options
  as in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- ln_sigmaR:

  Recruitment standard deviation on the log scale
  `[2 x n_pop x n_regions]` (default = `log(1)`). Index 1 is the early
  period (also used for the initial age deviations) and index 2 the late
  period. Note that
  [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)
  replaces these values when recruitment is linked in the DSEM.

- rec_seas_prop_input:

  Proportion of annual recruitment entering in each season
  `[n_pop x n_seas x n_sims]`, or by year
  `[n_pop x n_yrs x n_seas x n_sims]`, summing to one over seasons
  (default = all in season 1). Must be zero before `spawn_seas` when
  `rec_lag = 0`.

- recruitment_opt:

  Recruitment model (default = `"bh_rec"`). Options:

  - `"mean_rec"` (`0`): Mean recruitment, no stock-recruitment
    relationship

  - `"bh_rec"` (`1`): Beverton-Holt

  - `"ricker_rec"` (`2`): Ricker

  - `"resample_from_input"` (`999`): Uses `Rec_input` for the years it
    covers and resamples later years from it with replacement, which
    keeps the covariance of recruitment among regions

- rec_dd:

  Recruitment density dependence (default = `"global"`). Options:

  - `"local"` (`0`): Region-specific, or by population when `n_pop > 1`

  - `"global"` (`1`): Shared across regions, and across populations when
    `n_pop > 1`. Each population's proportion of the recruits is its
    proportion of `R0_input`

  Must be given when `n_pop > 1` and there is a curve.

- init_dd:

  Density dependence for the initial age structure, same options as
  `rec_dd` (default = `"global"`).

- use_rinit:

  Whether `rinit_input` is used for the initial age structure instead of
  `R0_input` (default = `0`). Options: `0` (no) or `1` (yes).

- init_age_strc:

  How the equilibrium initial age structure is solved (default = `2`).
  Options:

  - `"iterative"` (`0`): Iterates forward to approximate equilibrium

  - `"scalar_no_move"` (`1`): Scalar geometric series, no movement

  - `"matrix"` (`2`): Matrix geometric series with movement

  - `"scalar_plus_only"` (`3`): Movement below the plus group, scalar
    geometric series for the plus group

  The older `"free"` (`4`) is still read, as `InitDevs_type = "free"`.

- InitDevs_type:

  How the initial abundance is set (default = `NULL`, which is `"free"`
  under `init_age_strc = "free"` and `"devs"` otherwise). Options:

  - `"equil"` (`0`): Strict equilibrium, no initial deviations. The same
    as passing zeros in `ln_InitDevs_input`, so that argument is not
    used

  - `"devs"` (`1`): Log deviations from the equilibrium, drawn from the
    early `ln_sigmaR` unless `ln_InitDevs_input` is given

  - `"free"` (`2`): No equilibrium. `ln_InitDevs_input` are the initial
    log numbers at age for ages 2 and older, split by sex ratio, and
    must be given

- InitDevs_ages:

  Which ages get a drawn initial deviation under
  `InitDevs_type = "devs"` (default = `NULL`, which is `"all"`).
  Options:

  - `"all"`: All ages including the plus group

  - `"no_plus"`: All ages except the plus group, which follows the
    equilibrium

  - Integer vector of length `n_ages - 1`: Ages with the same value
    share the draw at the first of those ages, and `NA` fixes an age at
    zero

  Note that the default differs from
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
  which leaves out the plus group. Not used when `ln_InitDevs_input` is
  given.

- spawn_seas:

  Season in which spawning occurs (default = `1`).

- t_spawn:

  Fraction of `spawn_seas` elapsed before spawning (default = `0`). `0`
  spawns before any mortality and `1` after all of it.

- rec_lag:

  Lag in years between spawning and recruitment (default = `1`). `0`
  gives age-0 recruitment from the same year's spawning biomass, so
  recruits can only enter in `spawn_seas` or later.

- SR_ref_yr:

  Year index whose biological inputs are used for unfished spawning
  biomass per recruit (default = `1`). Should match `SR_ref_yr` in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- Rec_input:

  Recruitment `[n_pop x n_regions x n_input_yrs x n_sims]` (default =
  `NULL`). Required under `recruitment_opt = "resample_from_input"`.

- ln_InitDevs_input:

  Initial age deviations on the log scale, either
  `[n_pop x n_regions x (n_ages - 1) x n_sims]` for one curve shared by
  sex or `[n_pop x n_regions x (n_ages - 1) x n_sexes x n_sims]`
  (default = `NULL`, drawn). Pass zeros, or use
  `InitDevs_type = "equil"`, to start in equilibrium.

- ln_RecDevs_input:

  Recruitment deviations on the log scale
  `[n_pop x n_regions x n_input_yrs x n_sims]` (default = `NULL`,
  drawn). Used as given in the years they cover, with later years drawn
  as usual. Years covered by `Rec_input` use `Rec_input` instead.

- InitDevs_sex_spec:

  How initial age deviations are drawn across sexes when
  `ln_InitDevs_input` is `NULL` (default = `"est_shared_s"`). Options:

  - `"est_shared_s"`: One curve shared by all sexes

  - `"est_all"`: One curve per sex (requires `n_sexes > 1`)

- RecDevs_model:

  Process error model for the recruitment deviations (default =
  `"iid"`). Options:

  - `"iid"` (`1`): Independent

  - `"rw"` (`2`): Random walk

  - `"ar1"` (`3`): AR1, with the first year drawn from the stationary
    distribution

  Should match `RecDevs_model` in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- RecDevs_rho:

  AR1 correlation of the recruitment deviations `[n_pop x n_regions]`,
  inside (-1, 1) (default = `0`). Only used under
  `RecDevs_model = "ar1"`.

- sigmaR_switch:

  Year index where the recruitment deviations switch from the early to
  the late value of `ln_sigmaR` (default = `1`, the late value in every
  year).

- rec_seas_prop_model:

  Yearly deviations drawn on the seasonal proportions, as in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  (default = `"none"`). They need `rec_seas_prop_input` without years.
  Options:

  - `"none"` (`1`): No deviations

  - `"iid"` (`2`): Independent across years

  - `"rw"` (`3`): Random walk, starting from zero

  - `"ar1"` (`4`): First-order autoregressive

- sigma_rec_seas_prop:

  Standard deviation of those deviations `[n_pop x (n_seas - 1)]`, or
  with `n_sims` as a last dimension, or one value for all (default =
  `0`).

- rec_seas_prop_rho:

  AR1 correlation of those deviations, natural scale, dimensioned as
  `sigma_rec_seas_prop` (default = `0`).

- rec_seas_prop_devs_input:

  Deviations `[n_pop x n_yrs x (n_seas - 1) x n_sims]` (default =
  `NULL`, zero). Used as they are in the conditioning years, and
  replaced by the drawn deviations after them.

- rec_pop_prop_model:

  Yearly deviations drawn on the population proportions, as in
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md)
  (default = `"none"`). They need several populations under
  `rec_dd = "global"`, and the proportions they change are those of
  `R0_input`. Options:

  - `"none"` (`1`): No deviations

  - `"iid"` (`2`): Independent across years

  - `"rw"` (`3`): Random walk, starting from zero

  - `"ar1"` (`4`): First-order autoregressive

- sigma_rec_pop_prop:

  Standard deviation of those deviations `[n_pop - 1]`, or with `n_sims`
  as a last dimension, or one value for all (default = `0`).

- rec_pop_prop_rho:

  AR1 correlation of those deviations, natural scale, dimensioned as
  `sigma_rec_pop_prop` (default = `0`).

- rec_pop_prop_devs_input:

  Deviations `[(n_pop - 1) x n_yrs x n_sims]` (default = `NULL`, zero).
  Used as they are in the conditioning years, and replaced by the drawn
  deviations after them. Used in every year under
  `rec_pop_prop_model = "none"`.

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]` (default = `NULL`, the start of every season). See
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

## Value

Updated `sim_list` with recruitment inputs. Character options are stored
as integer codes.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
