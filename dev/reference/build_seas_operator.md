# Build the seasonal transition matrix for movement and mortality

Returns the matrix that advances numbers by region across one season,
combining movement and total mortality in the order set by
`move_timing`. The matrix is indexed `[from, to]`, as in `Movement`, so
that `N_new = t(N) %*% T`.

## Usage

``` r
build_seas_operator(
  Move,
  Z,
  Q = NULL,
  dur = 1,
  move_timing = 0,
  expm_nsub = 0,
  len = 1
)
```

## Arguments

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

- len:

  Each step's share of the season, in order (default = `1`, the season
  is one step).

## Value

Matrix `[n_regions x n_regions]`, indexed `[from, to]`.

## Details

With \\s = \exp(-Z)\\ and movement matrix \\M\\, the three forms are
\$\$T_0 = M \\ \mathrm{diag}(s), \qquad T_1 = \mathrm{diag}(s) \\ M,
\qquad T_2 = \left\[\exp\left(Q^\top \Delta -
\mathrm{diag}(Z)\right)\right\]^\top\$\$ where \\\Delta\\ is `dur`. The
three give the same result when `Z` is the same in every region, when
`Z` is zero, and when there is no movement.
