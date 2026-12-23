# Extract the lower and upper CDF indicators from an OSA observation

Returns the `cdf_lower` and `cdf_upper` indicators that the `"cdf"`
method of
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
switches on. For a plain numeric vector (during fitting) these are all
zero, so the density is the ordinary likelihood.

## Usage

``` r
osa_extract_cdf(xobs, n)
```

## Arguments

- xobs:

  An `"osa"` object or plain numeric vector.

- n:

  Length of the indicators when they are all zero (plain numeric
  `xobs`).

## Value

A list with vectors `lower` and `upper`, and `on`, which is `TRUE` only
under the `"cdf"` method.
