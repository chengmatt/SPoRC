# Population dynamics (numbers at age)

Advances numbers at age through every year and season. Recruitment
enters at the timing set by `rec_lag`, then movement, the biomass
quantities (from `compute_biom_y`), and mortality and ageing are
applied. `ZAA` must already be computed. Arrays named as outputs are
passed in with their dimensions set (usually zero, aside from any
initial year values) and returned filled over `1:n_yrs`. Called from
[`SPoRC_rtmb`](https://chengmatt.github.io/SPoRC/dev/reference/SPoRC_rtmb.md).

## Usage

``` r
get_population_projection(
  n_pop,
  n_regions,
  n_seas,
  n_ages,
  n_sexes,
  n_yrs,
  n_fish_fleets,
  n_est_rec_devs,
  rec_lag,
  rec_model,
  rec_dd,
  R0,
  rec_region_prop,
  rec_seas_prop,
  h_trans,
  R0_yr = NULL,
  natal_region,
  t_spawn,
  spawn_seas,
  seasdur,
  init_F,
  ln_RecDevs,
  sexratio,
  WAA,
  MatAA,
  natmort,
  Movement,
  stray_rate,
  sgl_seas_spawning_movement,
  use_spawning_movement = NULL,
  do_recruits_move,
  fish_sel,
  ret_sel,
  dmr,
  ZAA,
  NAA,
  NAA0,
  NAA_bef,
  NAA_aft,
  Rec,
  SSB,
  Total_Biom,
  Dynamic_SSB0,
  eff_SSB,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  SR_ref_yr = 1,
  sr_penalty = 0,
  sr_R0 = NULL,
  growth_mortality_year_fn = NULL,
  growth_mortality_state = NULL,
  expm_nsub = 0,
  n_est_naa_re = 0,
  ln_NAA = NULL,
  naa_re_ages = NULL,
  naa_re_yrs = NULL,
  naa_re_seas = NULL,
  naa_re_where = NULL,
  rec_settle_frac = NULL,
  rec_pop_scale = NULL
)
```

## Arguments

- n_pop, n_regions, n_seas, n_ages, n_sexes, n_yrs, n_fish_fleets:

  Model dimensions.

- n_est_rec_devs:

  Number of estimated recruitment deviations.

- rec_lag:

  Recruitment lag. `0` adds recruitment within the spawning season's
  biomass calculation, while a non-zero value adds it once a year before
  the seasons.

- rec_model, rec_dd, R0, rec_region_prop, rec_seas_prop, h_trans:

  Recruitment arguments passed to `Get_Det_Recruitment`.

- R0_yr:

  R0 by year when R0 has time blocks `[n_pop x n_yrs]` (default =
  `NULL`, a single `R0`). Only used for the recruitment computed each
  year; everything that needs one value still uses `R0`.

- natal_region, t_spawn, spawn_seas, seasdur, init_F:

  Timing and initial F arguments passed to `Get_Det_Recruitment`.

- ln_RecDevs:

  Log recruitment deviations `[n_pop x n_regions x n_yrs]`, multiplying
  deterministic recruitment for `y <= n_est_rec_devs`.

- sexratio:

  Recruitment sex ratio `[n_pop x n_regions x n_yrs x n_sexes]`.

- WAA, MatAA, natmort:

  Weight, maturity and natural mortality at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- Movement:

  Movement
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_seas x n_ages x n_sexes]`.

- stray_rate:

  Stray rate `[n_pop x n_yrs]`.

- sgl_seas_spawning_movement:

  Spawning movement onto natal grounds
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_ages x n_sexes]`.

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement` applies, as in
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  (default = `NULL`).

- do_recruits_move:

  Whether age-1 recruits move (`0` or `1`).

- fish_sel, ret_sel:

  Total and retained fishery selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- dmr:

  Discard mortality rate `[n_regions x n_yrs x n_seas x n_fish_fleets]`.

- ZAA:

  Total mortality at age, already computed
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- NAA, NAA0, NAA_bef, NAA_aft:

  Fished and unfished numbers at age, and numbers just before and after
  movement
  `[n_pop x n_regions x (n_yrs + 1) x n_seas x n_ages x n_sexes]`,
  filled here.

- Rec:

  Total recruitment before it is split among seasons
  `[n_pop x n_regions x n_yrs]`, filled here.

- SSB, Total_Biom, Dynamic_SSB0:

  Spawning, total and dynamic unfished spawning biomass
  `[n_pop x n_regions x n_yrs]`, filled here.

- eff_SSB:

  Effective spawning biomass, adjusted for natal homing
  `[n_pop x n_yrs]`, filled here.

- Mrate:

  Instantaneous movement rates
  `[n_pop x n_regions (from) x n_regions (to) x n_yrs x n_seas x n_ages x n_sexes]`
  (default = `NULL`). Required under `move_timing = 2`.

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`). Used under `move_timing = 2`.

- move_timing:

  Order of movement and mortality within a season (default = `0`): `0` =
  movement then mortality, `1` = mortality then movement, `2` =
  continuous (simultaneous) movement and mortality. See
  [`build_seas_operator`](https://chengmatt.github.io/SPoRC/dev/reference/build_seas_operator.md).

- SR_ref_yr:

  Year index for the weight, maturity, natural mortality and movement
  used in unfished spawning biomass per recruit, and so in `S0` (default
  = `1`). `n_yrs` uses the terminal year's weight at age. A caller that
  truncates the years must keep it within range.

- sr_penalty:

  Stock-recruitment curve fit as a penalty under mean recruitment
  (default = `0`): `0` = none, `1` = Beverton-Holt, `2` = Ricker. The
  curve's predicted recruitment is returned as `SR_pred`.

- sr_R0:

  Unfished recruitment the penalty curve is built at `[n_pop]` (default
  = `NULL`). Used when `sr_penalty > 0`.

- growth_mortality_year_fn:

  Function of `(y, NAA_y, growth_mortality_state)` called at the start
  of every year with that year's numbers at age
  `[n_pop x n_regions x n_ages x n_sexes]` and the state from the
  previous year (default = `NULL`). It returns a list with `state`,
  passed to the next call, and `ZAA_y`, `WAA_y` and `MatAA_y`, which
  replace that year's values.

- growth_mortality_state:

  Starting state for `growth_mortality_year_fn`, passed through the year
  loop and returned (default = `NULL`, the arrays are used as given).
  This is how cohort growth, whose plus group is averaged by numbers, is
  computed within the year loop.

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`). See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- n_est_naa_re:

  Number of estimated numbers at age random effects (default = `0`,
  deterministic numbers at age). Not taken from `dim(ln_NAA)`, which is
  non-zero whenever the setup function has run.

- ln_NAA:

  Log numbers at the start of a season
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, which
  replace the deterministic prediction wherever the state is turned on
  (default = `NULL`). Season one is the start of the year (after ageing
  and the plus group), and later seasons are states on the survival
  within the year.

- naa_re_ages, naa_re_yrs, naa_re_seas:

  Ages, years and seasons where the state is turned on (default =
  `NULL`).

- naa_re_where:

  Whether the state is turned on in each population and region (`0` or
  `1`) `[n_pop x n_regions]` (default = `NULL`, everywhere).

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]` (default = `NULL`, the start of the season). See
  [`get_settle_scale`](https://chengmatt.github.io/SPoRC/dev/reference/get_settle_scale.md).

- rec_pop_scale:

  Each population's proportion of the recruits by year, relative to that
  without deviations `[n_pop x n_yrs]` (default = `NULL`, the same in
  every year).

## Value

List with `NAA`, `NAA0`, `NAA_bef`, `NAA_aft`, `Rec`, `SSB`,
`Total_Biom`, `Dynamic_SSB0`, `eff_SSB`, `Aggregated_SSB` and
`Dynamic_Aggregated_SSB0` (by year, summed over populations and
regions), and `NAA_int`
`[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, the
season-integrated abundance for the spatial Baranov equation (filled
only under `move_timing = 2`, zero otherwise). Also returned are
`NAA_pred` (the deterministic numbers at age before the state replaces
them), `NAA_scalar` (the ratio of the state to that prediction, one
where the state is turned off), `SR_pred` (recruitment predicted by the
`sr_penalty` curve, one when it is not used) and
`growth_mortality_state` (the last state from
`growth_mortality_year_fn`).
