# Run internal OSA residuals for an index or catch data source

Helper function used within
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
for catch, discard, fishery index and survey index data (and their
at-age and population-specific forms), which are always continuous
observations.

## Usage

``` r
run_internal_index_osa(
  model,
  data,
  index_source,
  pop = FALSE,
  osa_method = NULL,
  parallel = FALSE,
  seed = 123
)
```

## Arguments

- model:

  Fitted model from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- data:

  Data list used to build `model`.

- index_source:

  Index or catch data source, as in
  [`index_osa_field_map`](https://chengmatt.github.io/SPoRC/dev/reference/index_osa_field_map.md).

- pop:

  Whether the data source is population-specific (default = `FALSE`).

- osa_method:

  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  method (default = `NULL`, which uses `"oneStepGaussianOffMode"`). See
  [`validate_osa_method`](https://chengmatt.github.io/SPoRC/dev/reference/validate_osa_method.md)
  for the allowed values.

- parallel:

  Whether to compute OSA residuals in parallel (default = `FALSE`).

- seed:

  Seed passed to
  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  (default = `123`).

## Value

A list (class `"sporc_osa"`) with `res`, a data frame with columns
`fleet`, `region`, `year`, `season`, `pop`, `age`, `sex`, `resid` and
`idx_type` (the `index_source`), or `NULL` (with a warning) if there are
no data. Regional index fleets fit with a multivariate normal have no
residuals and are left out with a warning. `age` and `sex` are `NA` for
sources that are not at age, and `region` or `sex` is `"summed"` for
at-age data summed over regions or sexes.
