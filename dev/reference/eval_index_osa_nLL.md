# Lognormal index likelihoods for observations registered for OSA residuals

Evaluated after
[`RTMB::OBS`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html) has
replaced the observation vector, so the likelihood uses the same values
the residuals are computed from. Observations are flattened and on the
log scale.

## Usage

``` r
eval_index_osa_nLL(
  nLL_arr,
  obs_vec,
  obs_map,
  Pred,
  SD,
  seas_Type,
  const,
  pop,
  bias_correct_oe = 0,
  seas_wt = NULL
)
```

## Arguments

- nLL_arr:

  Likelihood array, regional or population-specific.

- obs_vec:

  Observations, flattened and log scale, as returned by
  [`RTMB::OBS`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html).

- obs_map:

  Array index of each observation, from `arrayInd`.

- Pred:

  Predicted index
  `[n_pop x n_regions x n_years x n_seasons x n_fleets]`.

- SD:

  Index standard deviation, log scale.

- seas_Type:

  Whether each fleet is fit to a total over seasons.

- const:

  Constant added inside the log.

- pop:

  Whether the data source is population-specific.

- bias_correct_oe:

  Whether to bias-correct the lognormal by subtracting \\\sigma^2 / 2\\
  from the log prediction (default = `0`).

- seas_wt:

  Season weights, as in
  [`get_seas_pred`](https://chengmatt.github.io/SPoRC/dev/reference/get_seas_pred.md)
  (default = `NULL`).

## Value

`nLL_arr` with the fitted cells filled.
