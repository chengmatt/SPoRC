# Run internal OSA residuals for conditional age-at-length data

Helper function used within
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
when `comp_source` is `"Fish_caal"` or `"Srv_caal"`. Conditional
age-at-length data only use discrete likelihoods, and require
`do_internal_comp_osa = TRUE` in
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Usage

``` r
run_internal_caal_osa(
  model,
  data,
  comp_source,
  bins,
  bin_label,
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

- comp_source:

  Conditional age-at-length data source, `"Fish_caal"` or `"Srv_caal"`.

- bins:

  Vector of age bins used to label the residuals. Must cover every
  observed bin, not only those fit under a `*_bins` restriction.

- bin_label:

  Label for the bins, usually `"Age"`.

- osa_method:

  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  method (default = `NULL`, which uses the method from
  [`osa_discrete_method`](https://chengmatt.github.io/SPoRC/dev/reference/osa_discrete_method.md)).

- parallel:

  Whether to compute OSA residuals in parallel (default = `FALSE`).

- seed:

  Seed for the uniform draws used for discrete residuals (default =
  `123`).

## Value

A list (class `"sporc_osa"`) with `res`, a data frame with the same
columns as
[`run_internal_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/run_internal_comp_osa.md)
plus `len` (the first model length bin of each row), or `NULL` (with a
warning) if there are no data.
