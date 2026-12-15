# Operating model catch over one season at a trial F

Runs one season of the operating model from the numbers at the start of
the season, with the same mortality, movement and catch equation as
[`apply_pop_dy`](https://chengmatt.github.io/SPoRC/dev/reference/apply_pop_dy.md)
and
[`generate_fishery_catch_comp_idx`](https://chengmatt.github.io/SPoRC/dev/reference/generate_fishery_catch_comp_idx.md).
Only the `rec_lag = 0` recruitment step writes into `sim_env`, and the
annual cycle sets those values again.

## Usage

``` r
om_season_catch(
  N,
  F_seas,
  y,
  seas,
  sim,
  sim_env,
  target_units,
  spawn_recruits = FALSE
)
```

## Arguments

- N:

  Numbers at age at the start of the season, with known recruits added
  `[n_pop x n_regions x n_ages x n_sexes]`.

- F_seas:

  Trial F `[n_regions x n_fish_fleets]`.

- y, seas, sim:

  Year, season and replicate.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md).

- target_units:

  Catch units for each fleet `[n_fish_fleets]`: `1` for biomass (through
  `WAA_fish`), `0` for numbers.

- spawn_recruits:

  Whether this year's recruits enter this season from its own spawning
  biomass (`rec_lag = 0` in `spawn_seas`) (default = `FALSE`).

## Value

List with `catch` `[n_regions x n_fish_fleets]` in `target_units`,
`N_end` (survivors at the end of the season before ageing, dimensioned
as `N`) and `Rec_y` `[n_pop x n_regions]` (this year's recruitment under
`spawn_recruits`, `NULL` otherwise).
