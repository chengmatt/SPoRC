# Solve one season's F for a set of regions

Solves for log F in the cells being solved jointly with
`solve_log_catch_newton`, since catch in one cell falls as other fleets
in the same region fish harder.

## Usage

``` r
solve_om_season_F(
  F_seas,
  free,
  target_seas,
  N,
  y,
  seas,
  sim,
  sim_env,
  target_units,
  spawn_recruits,
  catch_f_max,
  catch_tol,
  catch_max_iter
)
```

## Arguments

- F_seas:

  This season's F so far `[n_regions x n_fish_fleets]`. Cells outside
  `free` are kept fixed.

- free:

  Cells to solve, counted down regions first.

- target_seas:

  Catch target `[n_regions x n_fish_fleets]`.

- N, y, seas, sim, sim_env, target_units, spawn_recruits:

  Passed to
  [`om_season_catch`](https://chengmatt.github.io/SPoRC/dev/reference/om_season_catch.md).

- catch_f_max, catch_tol, catch_max_iter:

  Solver settings, as in
  [`catch_to_F_om`](https://chengmatt.github.io/SPoRC/dev/reference/catch_to_F_om.md).

## Value

List with `F_seas`, solved in the `free` cells, and `capped`, the cells
left at `catch_f_max` because the target cannot be reached.
