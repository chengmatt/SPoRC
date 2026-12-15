# Composition negative log likelihood from the packed OSA vector

Reads the observation vector in the order
[`pack_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_comp_osa.md)
packed it, and evaluates the multinomial, Dirichlet-multinomial or
logistic normal likelihood of each region, sex, fleet and season. The
block lengths read here must match those packed, so `BinsArr` must be
the same in both.

## Usage

``` r
eval_comp_osa(
  nLL_arr,
  tracked,
  ExpArrFn,
  UseArr,
  TypeMat,
  LikeTypeVec,
  ISSArr,
  lnThetaArr,
  lnThetaAggVec,
  LNcorrArr,
  LNcorrAggVec,
  n_regions,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  n_model_bins,
  n_obs_bins,
  age_or_len,
  AgeingErrorFn,
  addtocomp,
  BinsArr = NULL,
  family = "discrete",
  zero_init = TRUE,
  pop = FALSE,
  n_pop = 1
)
```

## Arguments

- nLL_arr:

  Array for the negative log likelihood.

- tracked:

  Flat observation vector, from
  [`pack_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_comp_osa.md).

- ExpArrFn:

  Function of `(p, y, seas, f)` that returns the expected composition.

- UseArr:

  Indicator of the regions with observations.

- TypeMat:

  Composition type, see
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md).

- LikeTypeVec:

  Likelihood code of each fleet.

- ISSArr:

  Input sample sizes.

- lnThetaArr:

  Overdispersion or standard deviation of split and joint compositions,
  log scale.

- lnThetaAggVec:

  Overdispersion or standard deviation of aggregated compositions, log
  scale.

- LNcorrArr:

  Logistic normal correlation parameters of split and joint
  compositions.

- LNcorrAggVec:

  Logistic normal correlation parameters of aggregated compositions.

- n_regions, n_yrs, n_seas, n_fleets, n_sexes:

  Model dimensions.

- n_model_bins:

  Number of model bins.

- n_obs_bins:

  Number of observed bins.

- age_or_len:

  `0` for age and `1` for length compositions.

- AgeingErrorFn:

  Function of `(y, f)` that returns the ageing error matrix of that year
  and fleet, or the length bin map (which ignores both).

- addtocomp:

  Constant added to the proportions before they are normalized.

- BinsArr:

  Bins each fleet is fit over `[n_obs_bins x n_fleets]` (default =
  `NULL`, all bins). Must be the array given to
  [`pack_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_comp_osa.md).

- family:

  Likelihood family, `"discrete"` or `"continuous"` (default =
  `"discrete"`).

- zero_init:

  Whether `nLL_arr` is set to zero first (default = `TRUE`).

- pop:

  Whether the arrays have a leading population dimension (default =
  `FALSE`).

- n_pop:

  Number of populations (default = `1`).

## Value

`nLL_arr` filled with the negative log likelihood.
