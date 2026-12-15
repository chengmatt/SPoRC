# Predicted values at the observed ages

An at-age observation counts fish by the age they were read as, so the
prediction at each observed age sums the predictions at every model age
read as it, weighted by the fleet's ageing error. Units and discard
mortality are applied at the model age first.

## Usage

``` r
get_at_age_obs_prediction(
  source,
  arrays,
  p_idx,
  r_idx,
  s_idx,
  y,
  seas,
  obs_ages,
  f,
  ageing_error = NULL
)
```

## Arguments

- source, arrays, p_idx, r_idx, s_idx, y, seas, f:

  See
  [`get_at_age_prediction`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_prediction.md).

- obs_ages:

  Observed ages to predict.

- ageing_error:

  Ageing error `[n_years x n_ages x n_obs_ages]` for this fleet (default
  = `NULL`, the observed ages are the model ages).

## Value

Predicted values, the length of `obs_ages`.
