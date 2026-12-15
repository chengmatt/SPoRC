# Evaluate one composition data source from its OSA observation vectors

Runs
[`eval_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/eval_comp_osa.md)
over the discrete fleets and then the continuous fleets, on the vectors
from
[`pack_comp_source_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_comp_source_osa.md).
The two families are added together in `nLL_arr`.

## Usage

``` r
eval_comp_source_osa(
  nLL_arr,
  tracked_discrete,
  tracked_continuous,
  ObsArr,
  ExpArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  ISSArr,
  lnThetaArr,
  lnThetaAggVec,
  LNcorrArr,
  LNcorrAggVec,
  age_or_len,
  n_model_bins,
  comp_bins_spec,
  AgeingErrorArr = NULL,
  LenBinMap_fn = function(y, f) NA,
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  pop = FALSE,
  addtocomp = 0,
  seas_agg = 0
)
```

## Arguments

- nLL_arr:

  Negative log likelihood array
  `[n_regions x n_yrs x n_seas x n_sexes x n_fleets]`, with a leading
  population dimension when `pop = TRUE`.

- tracked_discrete:

  Registered observation vector of the discrete likelihoods, or `NULL`
  when no fleet uses that family.

- tracked_continuous:

  Registered observation vector of the continuous likelihoods, or `NULL`
  when no fleet uses that family.

- ObsArr:

  Observed compositions.

- ExpArr:

  Predicted numbers the compositions are formed from (catch, discards or
  survey available numbers at age or length).

- UseArr:

  Indicator of the cells that are fit.

- TypeMat:

  Composition type of each year and fleet `[n_yrs x n_fleets]`, see
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md).

- LikeTypeVec:

  Likelihood code of each fleet.

- ISSArr:

  Input sample size.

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

- age_or_len:

  `0` for age and `1` for length compositions.

- n_model_bins:

  Number of model bins (`n_ages` or `n_lens`).

- comp_bins_spec:

  Bins each fleet is fit over `[n_obs_bins x n_fleets]`, `0` or `1`. All
  ones fits every bin.

- AgeingErrorArr:

  Ageing error `[n_yrs x n_model_bins x n_obs_bins x n_fleets]`, only
  used for age compositions (default = `NULL`).

- LenBinMap_fn:

  Function of `(y, f)` that returns the map from model to observed
  length bins, only used for length compositions (default returns `NA`,
  where the observed bins are the model bins).

- n_pop:

  Number of populations.

- n_regions:

  Number of regions.

- n_yrs:

  Number of years.

- n_seas:

  Number of seasons.

- n_fleets:

  Number of fleets.

- n_sexes:

  Number of sexes.

- pop:

  Whether this is a population-specific data source, with a leading
  population dimension (default = `FALSE`).

- addtocomp:

  Constant added to compositions (default = `0`).

- seas_agg:

  Whether each fleet is fit to a total over seasons (`1`) or to its own
  season (`0`) (default = `0`).

## Value

`nLL_arr`, filled.
