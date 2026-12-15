# Index likelihoods for fleets not fit on the log scale

Fills the regional index likelihood for the normal and multivariate
normal fleets. Lognormal fleets are done in
[`eval_index_osa_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/eval_index_osa_nLL.md),
which must be called after this function, since registering the
observations for OSA residuals replaces the untransformed observations.
For a multivariate normal fleet, the total is in the first fitted cell
and the rest are zero.

## Usage

``` r
get_index_regional_nLL(
  nLL_arr,
  Use,
  Obs,
  Pred,
  SD,
  LikeType,
  Cov,
  seas_Type,
  const,
  n_fleets,
  bias_correct_oe = 0,
  seas_wt = NULL
)
```

## Arguments

- nLL_arr:

  Likelihood array `[n_regions x n_years x n_seasons x n_fleets]`.

- Use:

  Indicator array of the cells that are fit.

- Obs:

  Observed index, untransformed.

- Pred:

  Predicted index
  `[n_pop x n_regions x n_years x n_seasons x n_fleets]`.

- SD:

  Index standard deviation.

- LikeType:

  Likelihood code of each fleet, see
  [`get_index_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_index_nLL.md).

- Cov:

  List of covariance matrices, one per fleet. Only used by the
  multivariate normal.

- seas_Type:

  Whether each fleet is fit to a total over seasons.

- const:

  Constant added inside the log, passed to
  [`get_index_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_index_nLL.md).

- n_fleets:

  Number of fleets.

- bias_correct_oe:

  Passed to
  [`get_index_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_index_nLL.md)
  (default = `0`). Only affects the lognormal, which is not fit here.

- seas_wt:

  Season weights, as in
  [`get_seas_pred`](https://chengmatt.github.io/SPoRC/dev/reference/get_seas_pred.md)
  (default = `NULL`, seasons summed unweighted).

## Value

`nLL_arr` with the fitted cells filled.
