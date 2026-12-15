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
seas_operator_and_integral(Z, Q, dur = 1, expm_nsub = 0)
```

## Arguments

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

- expm_nsub:

  How the matrix exponential is computed under `move_timing = 2`
  (default = `0`): `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  and a value \\n \ge 1\\ uses the implicit backward Euler form \\(I -
  A/n)^{-n}\\. See
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md).

## Value

A list with

- `T`:

  Seasonal transition matrix indexed `[from, to]`, the same as
  `build_seas_operator(..., move_timing = 2)`

- `Integral`:

  \\\int_0^1 e^{A\tau}d\tau\\, where `Integral %*% N` is the
  season-integrated abundance
