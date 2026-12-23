# Seasonal transition and season-integrated abundance from one matrix exponential

Returns both the seasonal transition matrix and the season-integrated
abundance under `move_timing = 2`, from a single matrix exponential of
Van Loan's block, \$\$\exp\left(\begin{bmatrix} A & I \\ 0 &
0\end{bmatrix}\right) = \begin{bmatrix} e^{A} & \int_0^1 e^{A\tau}d\tau
\\ 0 & I\end{bmatrix}.\$\$ Every fished region and season needs both,
and a matrix exponential is costly to differentiate, so one exponential
is used rather than two.

## Usage

``` r
seas_operator_and_integral(Z, Q, dur = 1, expm_nsub = 0, len = 1)
```

## Arguments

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

A list with

- `T`:

  Seasonal transition matrix indexed `[from, to]`, the same as
  `build_seas_operator(..., move_timing = 2)`

- `Integral`:

  \\\int_0^1 e^{A\tau}d\tau\\, where `Integral %*% N` is the
  season-integrated abundance
