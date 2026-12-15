# Get the starting log sd of a covariate's observation error

Helper function that returns half the observed spread on each family's
own scale (the sd for the normal, the CV for the gamma and the sd of the
log for the lognormal). The tweedie and the families without a spread
parameter start at zero, a dispersion of one.

## Usage

``` r
dsem_cov_sd_start(y, family)
```

## Arguments

- y:

  Observations, with `NA` for missing years.

- family:

  Code of the covariate family.

## Value

Scalar log sd.
