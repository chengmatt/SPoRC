# Initial numbers at age

Numbers at age in the first model year, by population, region, age and
sex, at the equilibrium given by constant recruitment, mortality and
movement. `init_age_strc` sets how this equilibrium is solved, and
`ln_InitDevs` then deviates each age from it.

## Usage

``` r
Get_Init_NAA(
  init_age_strc,
  init_iter,
  n_regions,
  n_pop,
  n_sexes,
  n_ages,
  n_seas,
  n_fish_fleets,
  seasdur,
  rec_seas_prop,
  natmort,
  natmort_annual = collapse_natmort_annual(natmort, seasdur, seas_dim = 3),
  init_F,
  dmr,
  fish_sel,
  ret_sel,
  R0_r,
  sexratio,
  Movement,
  do_recruits_move,
  ln_InitDevs,
  Mrate = NULL,
  move_timing = 0,
  expm_nsub = 0,
  move_steps = NULL,
  rec_settle_frac = NULL
)
```

## Arguments

- init_age_strc:

  How the initial age structure is solved:

  - `"iterative"` (`0`): The annual cycle is run `init_iter` times

  - `"scalar_no_move"` (`1`): Scalar geometric series, with no movement
    at any age

  - `"matrix"` (`2`): Matrix geometric series, with movement at every
    age

  - `"scalar_plus_only"` (`3`): Movement below the plus group, and a
    scalar series for the plus group

  - `"free"` (`4`): No equilibrium. Ages 2 and older are
    `exp(ln_InitDevs)`, split by sex ratio

- init_iter:

  Number of annual cycles run when `init_age_strc = 0`.

- n_regions, n_pop, n_sexes, n_ages, n_seas, n_fish_fleets:

  Model dimensions (`n_ages` includes the plus group).

- seasdur:

  Season durations, as fractions of a year `[n_seas]`.

- rec_seas_prop:

  Proportion of annual recruitment entering in each season
  `[n_pop x n_seas]`.

- natmort:

  Natural mortality as a rate per year within each season
  `[n_pop x n_regions x n_seas x n_ages x n_sexes]`.

- natmort_annual:

  Annual natural mortality, the sum over seasons weighted by duration
  `[n_pop x n_regions x n_ages x n_sexes]`, used by the steps that
  advance a whole year at once (default = that sum from `natmort`).

- init_F:

  Fully selected fishing mortality during initialization
  `[n_regions x n_seas x n_fish_fleets]`. Zero gives an unfished
  population.

- dmr:

  Discard mortality rate during initialization
  `[n_regions x n_seas x n_fish_fleets]`.

- fish_sel, ret_sel:

  Total fishery selectivity at age and the proportion of those fish
  retained
  `[n_pop x n_regions x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- R0_r:

  Unfished recruitment in each region `[n_pop x n_regions]`.

- sexratio:

  Proportion of recruits by sex `[n_pop x n_regions x n_sexes]`.

- Movement:

  Seasonal movement
  `[n_pop x n_regions (from) x n_regions (to) x n_seas x n_ages x n_sexes]`.

- do_recruits_move:

  Whether recruits move in their first year: `0` = no (they stay in
  their region), `1` = yes (they move with every other age).

- ln_InitDevs:

  Log deviations for ages 2 and older
  `[n_pop x n_regions x (n_ages - 1) x n_sexes]`. A 3D array without the
  sex dimension is shared across sexes. Under `init_age_strc = 4` these
  are the numbers themselves rather than deviations from an equilibrium.

- Mrate:

  Instantaneous movement rates, with the same dimensions as `Movement`
  (default = `NULL`). Required under `move_timing = 2`.

- move_timing:

  Order of movement and mortality within a season (default = `0`): `0` =
  movement then mortality, `1` = mortality then movement, `2` = both at
  once. See
  [`build_seas_operator`](https://chengmatt.github.io/SPoRC/dev/reference/build_seas_operator.md).

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`): `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  and \\n \ge 1\\ uses the implicit backward Euler form. See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

- move_steps:

  The steps in the first year, with each one's season (`seas`), share of
  its season (`len`) and rates (`Mrate`, laid out as `Mrate` with the
  steps in place of the seasons) (default = `NULL`, each season one step
  at `Mrate`).

- rec_settle_frac:

  Fraction of each season elapsed when its recruits settle
  `[n_pop x n_seas]` (default = `NULL`, the start of the season). See
  [`get_settle_scale`](https://chengmatt.github.io/SPoRC/dev/reference/get_settle_scale.md).

## Value

Initial numbers at age `[n_pop x n_regions x n_ages x n_sexes]`.
