# Multinomial log-density for OSA residuals

Writes an \\A\\-bin multinomial as a sequence of conditional binomials
for [`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html),
following Trijoulet et al. (2023). Each of the first \\A-1\\ bins is a
binomial given the remainder, used according to its `keep` element, and
the last bin is set by the total. The conditional binomial CDF is also
added through `cdf_lower` and `cdf_upper`, so this works with both
`method = "cdf"` and `method = "oneStepGeneric"`. The number of trials
for each bin is the total left after the earlier bins, taken from the
observed counts, so it does not change with the value `oneStepPredict`
evaluates (as in RTMB's `dmultinom` OSA method and WHAM). Otherwise the
residuals are poorly calibrated, mostly at small sample sizes over many
bins.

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
