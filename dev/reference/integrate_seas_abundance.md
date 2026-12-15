# Season-integrated abundance under continuous movement

Computes \\\int_0^1 e^{A\tau} d\tau \\ N(0)\\, the abundance integrated
over the season, which the spatial Baranov catch equation needs under
`move_timing = 2`. Since fish move among regions while they are dying,
the usual \\F/Z \\ (1 - e^{-Z}) N\\ form does not hold. The integral
runs over the fraction of the season elapsed, since \\A = Q^\top
\Delta - \mathrm{diag}(Z)\\ already includes the season duration. It is
taken from one matrix exponential (see
[`seas_operator_and_integral`](https://chengmatt.github.io/SPoRC/dev/reference/seas_operator_and_integral.md)).

## Usage

``` r
integrate_seas_abundance(N, Z, Q, dur = 1, expm_nsub = 0)
```

## Arguments

- N:

  Numbers by region at the start of the season (length `n_regions`).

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

Season-integrated abundance by region (length `n_regions`). Multiplying
by fishing mortality by region gives catch.
