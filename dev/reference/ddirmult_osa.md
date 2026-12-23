# Dirichlet-multinomial log-density for OSA residuals

Same as
[`dmultinom_osa`](https://chengmatt.github.io/SPoRC/dev/reference/dmultinom_osa.md),
but each bin is a beta-binomial out of the fish left after the earlier
bins. Works with `method = "cdf"` and `method = "oneStepGeneric"` in
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html).

## Usage

``` r
ddirmult_osa(xobs, alpha, log = TRUE)
```

## Arguments

- xobs:

  An `"osa"` object from `oneStepPredict`, or a plain numeric count
  vector (length \\A\\) during fitting.

- alpha:

  Concentration parameters (length \\A\\), usually \\\alpha =
  \hat{p}\\\exp(\ln\theta)\\N\_{total}\\. Must match the form used in
  fitting.

- log:

  Whether the log-density is returned (default = `TRUE`).

## Value

The (log-)density.
