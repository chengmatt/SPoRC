# Choose the method for internal OSA residuals of discrete compositions

Helper function that validates a method the user gave, or picks the
default. Without random effects the `"cdf"` method gives the same
residuals as `"oneStepGeneric"` over every count a bin can hold, from
three model evaluations per bin rather than one per count, so it is the
default there. With random effects the `"cdf"` method takes the CDF
through the Laplace approximation, which is not exact, so
`"oneStepGeneric"` is the default.

## Usage

``` r
osa_discrete_method(model, osa_method)
```

## Arguments

- model:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- osa_method:

  Method the user gave, or `NULL` for the default.

## Value

Name of the
[`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
method.
