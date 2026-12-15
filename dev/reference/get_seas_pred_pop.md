# Sum a population-specific prediction over the seasons an observation is fit to

Same as
[`get_seas_pred`](https://chengmatt.github.io/SPoRC/dev/reference/get_seas_pred.md),
but for one population rather than summed over populations.

## Usage

``` r
get_seas_pred_pop(pred, p, r, y, seas, f, seas_agg, wt = NULL)
```

## Arguments

- pred:

  Prediction array
  `[n_pop x n_regions x n_years x n_seasons x n_fleets]`.

- p:

  Population index of the observation.

- r:

  Region index of the observation.

- y:

  Year index of the observation.

- seas:

  Season index of the observation.

- f:

  Fleet index of the observation.

- seas_agg:

  Whether the observation is a total over seasons (`1`) or not (`0`).

- wt:

  Season weights, as in
  [`get_seas_pred`](https://chengmatt.github.io/SPoRC/dev/reference/get_seas_pred.md)
  (default = `NULL`).

## Value

Predicted value (scalar).
