# Check the method for internal OSA residuals

Helper function that stops with an error unless `method` is
`"oneStepGeneric"`, `"oneStepGaussian"` or `"oneStepGaussianOffMode"`.
The `"cdf"` method cannot be chosen. Discrete compositions use it by
default when the model has no random effects (see
[`osa_discrete_method`](https://chengmatt.github.io/SPoRC/dev/reference/osa_discrete_method.md)),
and with random effects it is an approximation.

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
