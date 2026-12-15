# Numbers at the survey time within a season

Advances numbers by region from the start of a season to the survey time
`t_srv`, in the order set by `move_timing`. Under `move_timing` 0 and 1
fish stay in one region for the season, so this is \\N \exp(-t\_{srv}
Z)\\. Under `move_timing = 2` it is \\\exp(A \\ t\_{srv}) N\\ with \\A =
Q^\top \Delta - \mathrm{diag}(Z)\\. When `t_srv` differs by region,
region \\r\\ takes element \\r\\ of the population advanced to its own
survey time.

## Usage

``` r
survey_state(
  N,
  Move,
  Z,
  Q = NULL,
  dur = 1,
  t_srv = 0,
  move_timing = 0,
  expm_nsub = 0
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

  Instantaneous movement rate matrix `[n_regions x n_regions]`, indexed
  `[from, to]` as stored in `Mrate` (default = `NULL`). Required under
  `move_timing = 2`.

- dur:

  Season duration used to scale `Q`, usually `seasdur[seas]` (default =
  `1`). Only used under `move_timing = 2`.

- t_srv:

  Fraction of the season elapsed before the survey, by region (default =
  `0`). A single value is used for every region.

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

## Value

Numbers by region at the survey time (length `n_regions`).
