# Spawning biomass per recruit, by origin and destination region

Computes the unfished and fished spawning biomass per recruit behind the
Beverton-Holt and Ricker curves in
[`Get_Det_Recruitment`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Det_Recruitment.md),
by projecting one recruit per origin region through every age, season
and the plus group. This depends only on mortality, selectivity and
movement (not on `R0`, spawning biomass or the year), so a caller that
keeps these fixed across years (see `det_rec_args` in
[`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md))
can build it once and pass it to `Get_Det_Recruitment` as `sbpr_table`.

## Usage

``` r
Get_SBPR_Table(
  rec_dd,
  rec_region_prop,
  rec_seas_prop,
  n_pop,
  n_regions,
  n_ages,
  n_fish_fleets,
  WAA,
  MatAA,
  natmort,
  Movement,
  sgl_seas_spawning_movement,
  do_recruits_move,
  t_spawn,
  init_F,
  dmr,
  fish_sel,
  ret_sel,
  n_seas,
  spawn_seas,
  seasdur,
  sexratio_f,
  Mrate = NULL,
  move_timing = 0,
  expm_nsub = 0,
  use_spawning_movement = NULL,
  move_steps = NULL,
  rec_settle_frac = NULL
)
```

## Arguments

- rec_dd:

  Recruitment density dependence: `0` = within each population or
  region, `1` = shared across regions (only when `n_pop = 1`).

- rec_region_prop:

  Proportion of recruitment in each region `[n_pop x n_regions]`.

- rec_seas_prop:

  Proportion of recruitment in each season `[n_pop x n_seas]`. Must be
  zero before `spawn_seas` when `rec_lag = 0`.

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

- Movement:

  Seasonal movement
  `[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages]`.

- sgl_seas_spawning_movement:

  Spawning movement onto natal grounds when `n_pop > 1`
  `[n_pop x n_regions (from) x n_regions (to) x n_ages]`, applied when
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  is true.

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

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement` applies, as in
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  (default = `NULL`).

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`).

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]` (default = `NULL`, the start of the season). See
  [`get_settle_scale`](https://chengmatt.github.io/SPoRC/dev/reference/get_settle_scale.md).

## Value

List of `phi0` and `phiF`, the unfished and fished spawning biomass per
recruit at `R0 = 1`, as a matrix `[n_pop x n_regions]` under
`rec_dd = 0`, and a single value under `rec_dd = 1`.
`Get_Det_Recruitment` scales these by `R0` to give `S0` and `SF`.
