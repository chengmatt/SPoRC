# Turn TMB's atomic sparse log determinant on or off

Helper function used by
[`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md).
A moderated arrow puts a random effect in the precision, and TMB's
atomic sparse log determinant has no second derivative, so it is turned
off for the session when the arrows need it.

## Usage

``` r
set_dsem_logdet_atomic(value)
```

## Arguments

- value:

  `0` for the plain factorization, `1` for TMB's default.

## Value

The previous value, invisibly, or `NA` if RTMB does not expose the
setting.
