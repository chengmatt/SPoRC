# Evaluate CAAL likelihoods from the OSA observation vector

Reads the vector built by
[`pack_caal_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_caal_osa.md)
in the same order and evaluates each length bin's age composition with
[`Get_Comp_Likelihoods_OSA`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods_OSA.md),
so the observations stay in the model as
[`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
needs.

## Usage

``` r
eval_caal_osa(
  nLL_arr,
  tracked,
  ExpArrFn,
  UseArr,
  TypeMat,
  LikeTypeVec,
  ISSArr,
  lnThetaArr,
  lnThetaAggVec,
  n_regions,
  n_yrs,
  n_seas,
  n_lens,
  n_fleets,
  n_sexes,
  n_model_bins,
  n_obs_bins,
  AgeingErrorFn,
  addtocomp,
  BinsArr = NULL
)
```

## Arguments

- nLL_arr:

  Negative log-likelihood
  `[n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fleets]`, filled
  here.

- tracked:

  Observation vector from
  [`pack_caal_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_caal_osa.md).

- ExpArrFn:

  Function of `(y, seas, l, f)` returning the expected numbers at length
  and age for that group `[n_regions x n_ages x n_sexes]`.

- UseArr:

  Whether each observation is used
  `[n_regions x n_yrs x n_seas x n_lens x n_fleets]`.

- TypeMat:

  Composition structure `[n_yrs x n_fleets]`.

- LikeTypeVec:

  Likelihood type by fleet.

- ISSArr:

  Input sample sizes
  `[n_regions x n_yrs x n_seas x n_lens x n_sexes x n_fleets]`.

- lnThetaArr:

  Log overdispersion `[n_regions x n_sexes x n_fleets]`.

- lnThetaAggVec:

  Log overdispersion for aggregated compositions, by fleet.

- n_regions, n_yrs, n_seas, n_lens, n_fleets, n_sexes:

  Model dimensions.

- n_model_bins:

  Number of model age bins.

- n_obs_bins:

  Number of observed age bins.

- AgeingErrorFn:

  Function of `(y, f)` returning the ageing error matrix for that year
  and fleet.

- addtocomp:

  Small constant added to the proportions before normalizing.

- BinsArr:

  Observed age bins each fleet is fit over, as 0 or 1
  `[n_obs_bins x n_fleets]` (default = `NULL`, all bins). Must be the
  same as given to
  [`pack_caal_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_caal_osa.md).

## Value

Updated `nLL_arr`.
