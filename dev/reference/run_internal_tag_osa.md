# Run internal OSA residuals for conventional tagging data

Helper function used within
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
when `tag = TRUE` and a fitted `model` is supplied. Requires
`do_internal_conv_tag_osa = TRUE` in
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
A cell with no recaptures where the predicted recaptures are exactly
zero has no residual (see
[`pack_tag_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_tag_osa.md)).

## Usage

``` r
run_internal_tag_osa(
  model,
  data,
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

- osa_method:

  [`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  method (default = `NULL`, which uses the method from
  [`osa_discrete_method`](https://chengmatt.github.io/SPoRC/dev/reference/osa_discrete_method.md)
  for recovery compositions and `"oneStepGeneric"` for recovery counts).
  See
  [`validate_osa_method`](https://chengmatt.github.io/SPoRC/dev/reference/validate_osa_method.md)
  for the allowed values.

- parallel:

  Whether to compute OSA residuals in parallel (default = `FALSE`).

- seed:

  Seed for the uniform draws used for discrete residuals (default =
  `123`).

## Value

A list (class `"sporc_osa"`) with `res`, a data frame with columns
`fleet`, `region`, `pop_pool`, `age_pool`, `sex_pool`, `cohort`,
`release_year`, `release_region`, `release_season`, `recovery_year`,
`recovery_season`, `years_at_liberty`, `is_tail`, `resid`, `family` and
`comp_type` (`"Tag"`), or `NULL` (with a warning) if there are no
tagging data.
