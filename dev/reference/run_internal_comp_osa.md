# Run internal OSA residuals for a composition data source

Helper function used within
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
when a fitted `model` is supplied. Computes one-step-ahead residuals
with
[`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
on the compositions tracked inside the model, which requires
`do_internal_comp_osa = TRUE` in
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Usage

``` r
run_internal_comp_osa(
  model,
  data,
  comp_source,
  family,
  pop = FALSE,
  discard = FALSE,
  parallel = FALSE,
  bins,
  bin_label,
  osa_method = NULL,
  seed = 123
)
```

## Arguments

- model:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- data:

  Data list used to build `model`.

- comp_source:

  Composition data source, one of `"FishAge"`, `"FishLen"`, `"SrvAge"`
  or `"SrvLen"`.

- family:

  Which compositions to compute residuals for. Options:

  - `"discrete"`: Multinomial and Dirichlet-multinomial

  - `"continuous"`: Logistic-normal

- pop:

  Whether the data source is population-specific (default = `FALSE`).

- discard:

  Whether the data source is discards (default = `FALSE`).

- parallel:

  Whether to compute OSA residuals in parallel (default = `FALSE`).

- bins:

  Vector of age or length bins used to label the residuals. Must cover
  every observed bin, not only those fit under a `*_bins` restriction.

- bin_label:

  Label for the bins, `"Age"` or `"Length"`.

- osa_method:

  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  method (default = `NULL`, which uses the method from
  [`osa_discrete_method`](https://chengmatt.github.io/SPoRC/dev/reference/osa_discrete_method.md)
  for discrete and `"oneStepGaussianOffMode"` for continuous data). See
  [`validate_osa_method`](https://chengmatt.github.io/SPoRC/dev/reference/validate_osa_method.md)
  for the allowed values.

- seed:

  Seed for the uniform draws used for discrete residuals (default =
  `123`).

## Value

A list (class `"sporc_osa"`) with `res`, a data frame with columns
`fleet`, `index_label`, `year`, `index`, `resid`, `region`, `sex`,
`seas`, `pop` and `comp_type`, or `NULL` (with a warning) if there are
no data of that family.
