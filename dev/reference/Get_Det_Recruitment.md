# Deterministic recruitment

Recruitment by population and region under mean, Beverton-Holt or Ricker
recruitment, split among regions by the recruitment proportions.
Unfished spawning biomass per recruit is computed by projecting one
recruit through every age and season (see
[`Get_SBPR_Table`](https://chengmatt.github.io/SPoRC/dev/reference/Get_SBPR_Table.md)).
The equations are in the model equations vignette.

## Usage

``` r
Get_Det_Recruitment(
  recruitment_model,
  rec_dd,
  y,
  rec_lag,
  R0,
  rec_region_prop,
  rec_seas_prop,
  h,
  n_pop,
  n_regions,
  n_ages,
  n_fish_fleets,
  WAA,
  MatAA,
  natmort,
  SSB_vals,
  Movement,
  sgl_seas_spawning_movement,
  stray_rate,
  do_recruits_move,
  t_spawn,
  init_F,
  dmr,
  fish_sel,
  ret_sel,
  n_seas,
  spawn_seas,
  natal_region,
  seasdur,
  sexratio_f,
  Mrate = NULL,
  move_timing = 0,
  expm_nsub = 0,
  sbpr_table = NULL,
  use_spawning_movement = NULL,
  move_steps = NULL,
  stray_rate_yrs = NULL,
  rec_settle_frac = NULL
)
```

## Arguments

- recruitment_model:

  Recruitment model: `0` = mean recruitment, `1` = Beverton-Holt, `2` =
  Ricker.

- rec_dd:

  Recruitment density dependence: `0` = within each population or
  region, `1` = shared across regions (only when `n_pop = 1`).

- y:

  Year index.

- rec_lag:

  Lag in years between spawning and recruitment. `1` uses `SSB_vals`
  from that many years before, and `0` uses the same year's spawning
  biomass, which the caller must compute from survivors only.

- R0:

  Unfished recruitment by population `[n_pop]`.

- rec_region_prop:

  Proportion of recruitment in each region `[n_pop x n_regions]`.

- rec_seas_prop:

  Proportion of recruitment in each season `[n_pop x n_seas]`. Must be
  zero before `spawn_seas` when `rec_lag = 0`.

- h:

  Steepness `[n_pop x n_regions]`.

- n_pop:

  Number of populations.

- n_regions:

  Number of regions.

- n_ages:

  Number of ages (including the plus group).

- n_fish_fleets:

  Number of fishery fleets.

- WAA:

  Weight at age `[n_pop x n_regions x n_seas x n_ages]`.

- MatAA:

  Maturity at age `[n_pop x n_regions x n_seas x n_ages]`.

- natmort:

  Natural mortality as a rate per year in each season
  `[n_pop x n_regions x n_seas x n_ages]`.

- SSB_vals:

  Spawning biomass `[n_pop x n_regions x n_years]`.

- Movement:

  Seasonal movement
  `[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages]`.

- sgl_seas_spawning_movement:

  Spawning movement onto natal grounds when `n_pop > 1`
  `[n_pop x n_regions (from) x n_regions (to) x n_ages]`, applied when
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  is true.

- stray_rate:

  Stray rate by population, which scales each other population's
  contribution to recruitment in a natal region.

- do_recruits_move:

  Whether recruits move in their first year (`0` or `1`).

- t_spawn:

  Fraction of the spawning season elapsed before spawning.

- init_F:

  Initial fishing mortality `[n_regions x n_seas x n_fish_fleets]`.

- dmr:

  Discard mortality rate in the first year
  `[n_regions x n_seas x n_fish_fleets]`.

- fish_sel:

  Total fishery selectivity
  `[n_pop x n_regions x n_seas x n_ages x n_fish_fleets]`.

- ret_sel:

  Retained fishery selectivity
  `[n_pop x n_regions x n_seas x n_ages x n_fish_fleets]`.

- n_seas:

  Number of seasons.

- spawn_seas:

  Season in which spawning occurs.

- natal_region:

  Natal region of each population `[n_pop]`.

- seasdur:

  Season durations, as fractions of a year `[n_seas]`.

- sexratio_f:

  Female proportion of recruits `[n_pop x n_regions]`.

- Mrate:

  Instantaneous movement rates
  `[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages]`
  (default = `NULL`). Required under `move_timing = 2`.

- move_timing:

  Order of movement and mortality within a season (default = `0`). See
  [`build_seas_operator`](https://chengmatt.github.io/SPoRC/dev/reference/build_seas_operator.md).

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`). See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- sbpr_table:

  The list from
  [`Get_SBPR_Table`](https://chengmatt.github.io/SPoRC/dev/reference/Get_SBPR_Table.md)
  (default = `NULL`, built from the other arguments). A caller that runs
  this repeatedly with everything but `R0`, `SSB_vals` and `y` kept
  fixed (the usual case across years) can build the table once and pass
  it here.

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement` applies, as in
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  (default = `NULL`).

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`).

- stray_rate_yrs:

  Stray rate of each year's spawners `[n_pop x n_years]`, with the years
  of `SSB_vals` (default = `NULL`, `stray_rate` in every year).

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]` (default = `NULL`, the start of the season). See
  [`get_settle_scale`](https://chengmatt.github.io/SPoRC/dev/reference/get_settle_scale.md).

## Value

Recruitment `[n_pop x n_regions]`.
