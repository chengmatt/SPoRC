# Numbers at spawning within a season

Advances numbers by region from the start of a season to the spawning
time `t_spawn`, in the order set by `move_timing`:

- `0`: Fish move at the start of the season and spawn where they moved
  to, after `t_spawn` of the season's mortality

- `1`: Fish spawn where they started, after `t_spawn` of the season's
  mortality, and move at the end of the season

- `2`: Movement and mortality are applied together up to `t_spawn`, so
  spawners are partly redistributed

## Usage

``` r
spawn_state(
  N,
  Move,
  Z,
  Q = NULL,
  dur = 1,
  t_spawn = 0,
  move_timing = 0,
  expm_nsub = 0,
  spawn_move = NULL,
  len = 1
)
```

## Arguments

- N:

  Numbers by region at the start of the season (length `n_regions`).

- Move:

  Movement matrix `[n_regions x n_regions]`, indexed `[from, to]` as
  stored in `Movement`. Used under `move_timing` 0 and 1.

- Z:

  Total mortality by region for this season, already scaled by the
  season duration (as in `ZAA`). Zeros give a movement-only step.

- Q:

  Instantaneous movement rates of the season's steps,
  `[n_regions x n_regions x step]`, indexed `[from, to, step]` as stored
  in `Mrate` (default = `NULL`). A season not split into steps is one
  step, its rates a matrix. Required under `move_timing = 2`, where the
  steps are applied in order, each at its own rates.

- dur:

  Season duration used to scale `Q`, usually `seasdur[seas]` (default =
  `1`). Only used under `move_timing = 2`.

- t_spawn:

  Fraction of the season elapsed before spawning, between 0 and 1
  (default = `0`).

- move_timing:

  Order of movement and mortality within a season (default = `0`): `0` =
  movement then mortality, `1` = mortality then movement, `2` =
  continuous (simultaneous) movement and mortality.

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`): `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  and a value \\n \ge 1\\ uses the implicit backward Euler form \\(I -
  A/n)^{-n}\\. See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- spawn_move:

  Natal homing matrix at spawning `[region_from, region_to]` (default =
  `NULL`, no homing). Under `move_timing = 0` fish home after they move
  and before the mortality up to spawning, while under 1 and 2 they home
  after that mortality. This is the same order as in
  [`biom_at_spawn`](https://chengmatt.github.io/SPoRC/dev/reference/biom_at_spawn.md).

- len:

  Each step's share of the season, in order (default = `1`, the season
  is one step).

## Value

Numbers by region at spawning (length `n_regions`).
