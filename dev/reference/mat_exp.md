# Matrix exponential of a movement rate matrix

Returns \\e^{A}\\ for an instantaneous rate matrix \\A\\, either exactly
or with an implicit (backward Euler) approximation. Used by
[`Get_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Movement.md)
and the `move_timing = 2` movement steps.

## Usage

``` r
mat_exp(A, expm_nsub = 0)
```

## Arguments

- A:

  Square rate matrix, dense or sparse, already scaled by the time step
  (this returns \\e^{A}\\, not \\e^{A \Delta}\\).

- expm_nsub:

  How the exponential is evaluated (default = `0`). `0` uses
  [`Matrix::expm`](https://rdrr.io/pkg/Matrix/man/expm-methods.html),
  while a power of two \\n \ge 1\\ uses backward Euler with \\n\\
  substeps, which is faster but less accurate.

## Value

A dense matrix with the same dimensions as `A`.
