# Extract the fixed numeric values of an OSA observation

Returns the plain numeric values of an observation, as WHAM's
`asDouble()` does. These are used for the running remainder of a
composition, so that when
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
perturbs one bin, the count in all other bins stays fixed. Otherwise the
remainder can become negative and give `NaN` densities (mostly with
random effects turned off).

## Usage

``` r
osa_extract_values(xobs)
```

## Arguments

- xobs:

  An `"osa"` object from `oneStepPredict` (with `@x` and `@keep`), or a
  plain numeric vector during fitting.

## Value

Observed counts, as a plain numeric vector.
