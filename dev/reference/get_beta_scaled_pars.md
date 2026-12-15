# Shape parameters of a scaled beta prior

Converts a mean and standard deviation on `[low, high]` to the shape
parameters of a beta distribution on `[0, 1]`. Used for the beta prior
on steepness, which is bounded on \\\[0.2, 1\]\\ by default.

## Usage

``` r
get_beta_scaled_pars(low, high, mu, sigma)
```

## Arguments

- low:

  Lower bound.

- high:

  Upper bound.

- mu:

  Prior mean, on the `[low, high]` scale.

- sigma:

  Prior standard deviation, on the `[low, high]` scale. The variance
  rescaled to `[0, 1]` must be less than \\\bar{\mu}(1 - \bar{\mu})\\,
  where \\\bar{\mu}\\ is the rescaled mean.

## Value

A vector `c(alpha, beta, low, scale)`, where `scale = high - low`.
