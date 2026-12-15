# Convert catch advice to fishing mortality in the operating model

Finds the F by region, season and fleet that gives a retained catch in
year `y` equal to `target`, running the operating model one season at a
time. Fleets in the same region share total mortality, catch taken in
earlier seasons is removed before later seasons are fished, fish move as
the operating model moves them, and under `rec_lag = 0` this year's
recruits come from the spawning biomass the trial F leaves.

## Usage

``` r
catch_to_F_om(
  target,
  y,
  sim,
  sim_env,
  target_units = "biom",
  catch_f_max = 5,
  catch_tol = 1e-06,
  catch_max_iter = 100
)
```

## Arguments

- target:

  Retained catch for year `y` in `target_units`
  `[n_regions x n_seas x n_fish_fleets]` (required). Zero means no
  fishing.

- y:

  Year being fished (required). Its numbers at age at the start of the
  year must exist, so call after `run_annual_cycle(y - 1, ...)`.

- sim:

  Simulation replicate (required).

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
  (required). Under cohort growth, year `y`'s growth is set up here,
  from the same numbers the annual cycle uses.

- target_units:

  Units of `target`, one value for all fleets or one per fleet (default
  = `"biom"`). Options:

  - `"abd"` (`0`): Numbers

  - `"biom"` (`1`): Biomass, through `WAA_fish`

  This is separate from each fleet's `catch_units`.

- catch_f_max:

  Upper bound on F (default = `5`), as in
  [`Do_Population_Projection`](https://chengmatt.github.io/SPoRC/dev/reference/Do_Population_Projection.md).

- catch_tol:

  Relative catch tolerance (default = `1e-6`).

- catch_max_iter:

  Maximum number of iterations per solve (default = `100`).

## Value

List with `Fmort` `[n_regions x n_seas x n_fish_fleets]`, to write into
`sim_env$Fmort[, y, , , sim]`, and `resid`, the relative catch miss in
each cell.

## See also

Other Closed Loop Simulations:
[`condition_closed_loop_simulations()`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md),
[`get_closed_loop_reference_points()`](https://chengmatt.github.io/SPoRC/dev/reference/get_closed_loop_reference_points.md)
