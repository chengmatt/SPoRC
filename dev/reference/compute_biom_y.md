# Compute biomass

Computes the biomass quantities at spawning for year `y` and season
`seas` (always the spawning season), using
[`biom_at_spawn`](https://chengmatt.github.io/SPoRC/dev/reference/biom_at_spawn.md).

## Usage

``` r
compute_biom_y(
  y,
  seas,
  NAA,
  NAA0,
  WAA,
  MatAA,
  ZAA,
  natmort,
  t_spawn,
  seasdur,
  n_seas,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  sgl_seas_spawning_movement,
  natal_region,
  stray_rate,
  Movement = NULL,
  Mrate = NULL,
  move_timing = 0,
  do_recruits_move = 1,
  expm_nsub = 0,
  use_spawning_movement = NULL,
  move_steps = NULL,
  pool_pops = FALSE
)
```

## Arguments

- y:

  Year index.

- seas:

  Season index.

- NAA, NAA0:

  Fished and unfished numbers at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- WAA, MatAA, ZAA, natmort:

  Weight, maturity, total mortality and natural mortality rate at age,
  with the same dimensions.

- t_spawn:

  Fraction of the season elapsed at spawning.

- seasdur:

  Season durations.

- n_seas, n_pop, n_regions, n_ages, n_sexes:

  Model dimensions.

- sgl_seas_spawning_movement:

  Natal homing movement
  `[n_pop x n_regions x n_regions x n_yrs x n_ages x n_sexes]`.

- natal_region:

  Natal region of each population.

- stray_rate:

  Stray rates `[n_pop x n_yrs]`.

- Movement, Mrate:

  Movement and movement rates
  `[n_pop x n_regions x n_regions x n_yrs x n_seas x n_ages x n_sexes]`
  (default = `NULL`).

- move_timing, do_recruits_move, expm_nsub:

  Movement timing, whether age-1 fish move, and how the matrix
  exponential is computed, as in
  [`biom_at_spawn`](https://chengmatt.github.io/SPoRC/dev/reference/biom_at_spawn.md).

- use_spawning_movement:

  Whether `sgl_seas_spawning_movement` applies, as in
  [`spawn_move_on`](https://chengmatt.github.io/SPoRC/dev/reference/spawn_move_on.md)
  (default = `NULL`).

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`).

- pool_pops:

  Whether every population is on one stock-recruitment curve, so that
  `eff_SSB_y` is the spawning biomass of all of them (default =
  `FALSE`).

## Value

List of `Total_Biom_y`, `SSB_y`, `Dynamic_SSB0_y` and `eff_SSB_y`.
