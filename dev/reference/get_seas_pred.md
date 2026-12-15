# Sum a prediction over the seasons an observation is fit to

Returns the prediction for one observation, summed over populations. A
data source fit as `"aggSeas"` is compared to the total over seasons,
while one fit as `"spltSeas"` is compared to its own season.

## Usage

``` r
get_seas_pred(pred, r, y, seas, f, seas_agg, wt = NULL)
```

## Arguments

- pred:

  Prediction array
  `[n_pop x n_regions x n_years x n_seasons x n_fleets]`.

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

  Season weights `[n_regions x n_years x n_seasons x n_fleets]` applied
  before the seasons are summed (default = `NULL`, unweighted). A
  fishery index uses
  [`get_fish_idx_seas_wt`](https://chengmatt.github.io/SPoRC/dev/reference/get_fish_idx_seas_wt.md).

## Value

Predicted value (scalar).
