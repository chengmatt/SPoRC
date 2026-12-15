# Quantity at model age an at-age data source is drawn from

The same quantity the estimation model predicts in
[`get_at_age_prediction`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_prediction.md):
catch at age, discards at age (dead discards divided by the discard
mortality rate), or survey index at age, in weight when the fleet
reports weight. Seasons in `seasons` are summed.

## Usage

``` r
at_age_quantity(sim_env, source, y, seasons, f, sim)
```

## Arguments

- sim_env:

  Simulation environment, after the year's dynamics.

- source:

  `"catch"`, `"discard"` or `"srv_idx"`.

- y:

  Year index.

- seasons:

  Seasons to sum, one for a seasonal data source.

- f:

  Fleet index.

- sim:

  Replicate index.

## Value

Array `[n_pop x n_regions x n_ages x n_sexes]`.
