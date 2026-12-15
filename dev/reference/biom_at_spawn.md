# Biomass at spawning for one year and season

Computes total biomass, spawning biomass, dynamic unfished spawning
biomass and effective spawning biomass at the spawning time. The same
calculation is used in the model, the projection and the operating
model.

## Usage

``` r
biom_at_spawn(
  NAA_s,
  NAA0_s,
  WAA_s,
  MatAA_s,
  ZAA_s,
  natmort_s,
  spawn_move_s,
  stray_rate_y,
  t_spawn,
  seasdur_seas,
  n_seas,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  natal_region,
  Movement_s = NULL,
  Mrate_s = NULL,
  move_timing = 0,
  do_recruits_move = 1,
  expm_nsub = 0
)
```

## Arguments

- NAA_s:

  Numbers at age at the start of the season
  `[n_pop x n_regions x 1 x 1 x n_ages x n_sexes]`.

- NAA0_s:

  Unfished numbers at age, with the same dimensions.

- WAA_s:

  Weight at age, with the same dimensions.

- MatAA_s:

  Maturity at age, with the same dimensions.

- ZAA_s:

  Total mortality over the season, with the same dimensions.

- natmort_s:

  Natural mortality rate, with the same dimensions.

- spawn_move_s:

  Natal homing movement
  `[n_pop x n_regions x n_regions x 1 x n_ages x n_sexes]`, only used by
  a single-season model with more than one population (`NULL`
  otherwise).

- stray_rate_y:

  This year's stray rates `[n_pop]`, only used by a model with more than
  one population (`NULL` otherwise).

- t_spawn:

  Fraction of the season elapsed at spawning.

- seasdur_seas:

  Duration of this season, as a fraction of the year.

- n_seas, n_pop, n_regions, n_ages, n_sexes:

  Model dimensions.

- natal_region:

  Natal region of each population.

- Movement_s:

  Movement `[n_pop x n_regions x n_regions x 1 x 1 x n_ages x n_sexes]`
  (default = `NULL`, when movement does not happen at spawning).

- Mrate_s:

  Movement rates, with the same dimensions as `Movement_s` (default =
  `NULL`).

- move_timing:

  Order of movement and mortality within a season (default = `0`). Under
  `0` movement has already happened, while under `1` and `2` the fish
  are advanced to the spawning time with
  [`spawn_state`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_state.md),
  which also applies the mortality up to spawning.

- do_recruits_move:

  Whether age-1 fish move (default = `1`).

- expm_nsub:

  How the matrix exponential is computed (default = `0`). See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

## Value

List of `Total_Biom_y`, `SSB_y`, `Dynamic_SSB0_y` and `eff_SSB_y`.
