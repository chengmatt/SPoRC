# Call RTMB::oneStepPredict for internal OSA residuals

Helper function used by the internal OSA functions. Passes
`discreteSupport` and `range` to
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html) only
when they are not `NULL`, and when `parallel = TRUE` points
[`TMB::openmp`](https://rdrr.io/pkg/TMB/man/openmp.html) at the model's
DLL, so that parallel runs do not fail when more than one TMB model is
loaded (e.g., with `compResidual`).

## Usage

``` r
osa_one_step_predict(
  model,
  ...,
  discreteSupport = NULL,
  range = NULL,
  parallel = FALSE
)
```

## Arguments

- model:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- ...:

  Further arguments passed to
  [`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html).

- discreteSupport:

  Values a discrete observation can take (default = `NULL`, not passed).

- range:

  Interval the continuous part of a partly discrete observation is
  integrated over, e.g., `c(0, Inf)` for a Tweedie (default = `NULL`,
  not passed).

- parallel:

  Whether to compute OSA residuals in parallel (default = `FALSE`). Runs
  serially with a warning if the DLL cannot be set.

## Value

The [`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
output.
