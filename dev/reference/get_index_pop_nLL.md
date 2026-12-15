# Population-specific index likelihoods on the arithmetic scale

Same as
[`get_index_regional_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/get_index_regional_nLL.md),
but for the population-specific index and normal fleets only.
Multivariate normal fleets are fit on the log scale here, through
[`eval_index_osa_nLL`](https://chengmatt.github.io/SPoRC/dev/reference/eval_index_osa_nLL.md)
with the lognormal fleets.

## Usage

``` r
get_index_pop_nLL(
  nLL_arr,
  Use,
  Obs,
  Pred,
  SD,
  LikeType,
  seas_Type,
  n_fleets,
  seas_wt = NULL
)
```

## Arguments

- nLL_arr:

  Likelihood array
  `[n_pop x n_regions x n_years x n_seasons x n_fleets]`.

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

- seas_Type:

  Whether each fleet is fit to a total over seasons.

- n_fleets:

  Number of fleets.

- seas_wt:

  Season weights, as in
  [`get_seas_pred`](https://chengmatt.github.io/SPoRC/dev/reference/get_seas_pred.md)
  (default = `NULL`).

## Value

`nLL_arr` with the fitted cells filled.
