# Draw parameter deviations from the joint covariance

Draws multivariate normal deviations with mean zero from the covariance
or precision in `cov_obj`.

## Usage

``` r
refpt_draw_devs(cov_obj, n_draw)
```

## Arguments

- cov_obj:

  Output of
  [`refpt_par_cov`](https://chengmatt.github.io/SPoRC/dev/reference/refpt_par_cov.md).

- n_draw:

  Number of draws.

## Value

Matrix of deviations `[n_draw x n_par]`.
