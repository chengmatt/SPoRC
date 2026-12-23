# Multinomial log-density for OSA residuals

Splits a multinomial over \\A\\ bins into one binomial per bin. Each bin
is a binomial out of the fish left after the earlier bins. The last bin
is whatever is left, so it adds nothing to the likelihood. Works with
`method = "cdf"` and `method = "oneStepGeneric"` in
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html).

## Usage

``` r
dmultinom_osa(xobs, p, log = TRUE)
```

## Arguments

- xobs:

  An `"osa"` object from `oneStepPredict`, or a plain numeric count
  vector (length \\A\\) during fitting.

- p:

  Predicted proportions (length \\A\\), normalized here.

- log:

  Whether the log-density is returned (default = `TRUE`).

## Value

The (log-)density.

## Details

To get the residual for a bin, `oneStepPredict` tries different counts
in that bin. The number of fish left always comes from the observed
counts, so it stays the same whichever count is tried (as in RTMB's
`dmultinom` OSA method and WHAM). Otherwise the residuals are poorly
calibrated, mostly at small sample sizes over many bins.

A count above the number of fish left is impossible, so 1000 is taken
off the log-density for each extra fish. A log-density of `-Inf` is not
used because it gives `NaN` in the Laplace approximation when the model
has random effects.
