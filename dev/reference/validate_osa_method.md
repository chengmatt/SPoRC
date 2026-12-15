# Check the method for internal OSA residuals

Helper function that stops with an error unless `method` is
`"oneStepGeneric"`, `"oneStepGaussian"` or `"oneStepGaussianOffMode"`.
The `"cdf"` method is not allowed, since it can give poorly calibrated
residuals for the discrete likelihoods used here.

## Usage

``` r
validate_osa_method(method)
```

## Arguments

- method:

  Name of the
  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  method.

## Value

`method`, invisibly.
