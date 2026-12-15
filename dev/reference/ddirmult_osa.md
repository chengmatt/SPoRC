# Dirichlet-multinomial log-density for OSA residuals

Writes an \\A\\-bin Dirichlet-multinomial as a sequence of conditional
beta-binomials for
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html),
following Trijoulet et al. (2023). Each of the first \\A-1\\ bins is a
beta-binomial given the remainder, used according to its `keep` element.
The conditional beta-binomial CDF is also added through `cdf_lower` and
`cdf_upper`, so this works with both `method = "cdf"` and
`method = "oneStepGeneric"`. The number of trials is kept fixed as in
[`dmultinom_osa`](https://chengmatt.github.io/SPoRC/dev/reference/dmultinom_osa.md).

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
