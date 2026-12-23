# Build annual transition matrices for the plus group

Builds the annual survival and movement matrices for the penultimate age
and the plus group, under unfished and fished conditions, by combining
each season in turn. These are used by
[`solve_plus_group`](https://chengmatt.github.io/SPoRC/dev/reference/solve_plus_group.md)
to solve for the equilibrium plus group. Inputs are for one population.

## Usage

``` r
build_plus_group_T(
  M_penult,
  M_plus,
  F_penult,
  F_plus,
  Mov_penult,
  Mov_plus,
  n_regions,
  n_seas,
  seasdur,
  Mrate_penult = NULL,
  Mrate_plus = NULL,
  move_timing = 0,
  expm_nsub = 0,
  move_steps = NULL
)
```

## Arguments

- M_penult:

  Natural mortality for the penultimate age, as an annual rate
  `[n_regions x n_seas]`.

- M_plus:

  Natural mortality for the plus group, as an annual rate
  `[n_regions x n_seas]`.

- F_penult:

  Fishing mortality per season for the penultimate age, summed across
  fleets `[n_regions x n_seas]`.

- F_plus:

  Fishing mortality per season for the plus group, summed across fleets
  `[n_regions x n_seas]`.

- Mov_penult:

  Movement matrices for the penultimate age, from region (rows) to
  region (columns) `[n_regions x n_regions x n_seas]`.

- Mov_plus:

  Movement matrices for the plus group
  `[n_regions x n_regions x n_seas]`.

- n_regions:

  Number of regions.

- n_seas:

  Number of seasons.

- seasdur:

  Duration of each season as a fraction of the year `[n_seas]`.

- Mrate_penult:

  Instantaneous movement rates for the penultimate age
  `[n_regions x n_regions x n_seas]` (default = `NULL`). Required when
  `move_timing = 2`.

- Mrate_plus:

  Instantaneous movement rates for the plus group
  `[n_regions x n_regions x n_seas]` (default = `NULL`). Required when
  `move_timing = 2`.

- move_timing:

  Order of movement and mortality within a season (default = `0`): `0`
  movement then mortality, `1` mortality then movement, `2` continuous.
  See
  [`build_seas_operator`](https://chengmatt.github.io/SPoRC/dev/reference/build_seas_operator.md).

- expm_nsub:

  Matrix exponential method under `move_timing = 2` (default = `0`): `0`
  uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  while a value \\n \ge 1\\ uses \\n\\ backward Euler substeps. See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- move_steps:

  The steps, with each one's season and share of it (`seas`, `len`) and
  its rates for the two ages (`Mrate_penult`, `Mrate_plus`,
  `[n_regions x n_regions x n_steps]`) (default = `NULL`, each season
  one step at `Mrate_penult` and `Mrate_plus`).

## Value

A list of four `[n_regions x n_regions]` matrices: `T_penult_unfished`,
`T_plus_unfished`, `T_penult_fished` and `T_plus_fished`.
