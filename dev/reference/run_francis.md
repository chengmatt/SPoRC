# Run iterative Francis reweighting

Runs an iterative Francis reweighting procedure for the fishery and
survey age and length compositions (pooled and population-specific,
including discards) and the conditional age-at-length compositions.
Weights are reset to 1 in the first iteration, and in each iteration the
model is fit and the weights are updated with
[`do_francis_reweighting`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md).

## Usage

``` r
run_francis(
  data,
  parameters,
  mapping,
  random = NULL,
  n_francis_iter = 10,
  newton_loops = 0
)
```

## Arguments

- data:

  Data list used to fit the model, with the composition weights (`Wt_*`)
  that are updated.

- parameters:

  Parameter list passed to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- mapping:

  Mapping list passed to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).

- random:

  Character vector of random effects passed to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
  (default = `NULL`).

- n_francis_iter:

  Number of Francis reweighting iterations (default = `10`).

- newton_loops:

  Number of Newton loops passed to
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
  (default = `0`).

## Value

A named list with:

- `obj`:

  Fitted model from the final iteration, with `$data`, `$parameters`,
  `$mapping`, `$random` and `$rep` attached. `obj$data` holds the
  weights used in that final fit.

- `start_mean_francis`, `end_mean_francis`:

  Observed and expected mean ages and lengths from the first and final
  iterations, as returned by
  [`do_francis_reweighting`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md).

- `start_mean_francis_caal`, `end_mean_francis_caal`:

  The same for the conditional age-at-length compositions.

- `recorded_weights`:

  Data frame of Francis weights from every iteration for the pooled and
  population-specific age and length compositions, with columns
  `Region`, `Year`, `Seas`, `Sex`, `Fleet`, `Weight`, `Type`, `Pop`
  (`NA` for pooled compositions) and `iter`. Conditional age-at-length
  weights are not recorded.

## See also

Other Francis Reweighting:
[`do_francis_reweighting()`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  out <- run_francis(data = data, parameters = parameters,
                     mapping = mapping, random = NULL,
                     n_francis_iter = 5, newton_loops = 3)
  out$obj
  out$end_mean_francis
  out$recorded_weights
} # }
```
