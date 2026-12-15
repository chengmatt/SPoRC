# Negative log likelihood of one composition data source

Loops over every year, season, fleet (and population, for a
population-specific data source) of one composition data source, and
calls
[`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md)
on each cell that is fit. Used for the retained, discard and survey
compositions, for ages and lengths, regional and population-specific.

## Usage

``` r
get_comp_source_nLL(
  nLL_arr,
  ObsArr,
  ExpArr,
  UseArr,
  ISSArr,
  WtArr,
  TypeMat,
  LikeTypeVec,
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
  comp_const_obs = 1,
  do_internal_comp_osa = FALSE,
  tracked_discrete = NULL,
  tracked_continuous = NULL,
  seas_agg = 0
)
```

## Arguments

- nLL_arr:

  Negative log likelihood array
  `[n_regions x n_yrs x n_seas x n_sexes x n_fleets]`, with a leading
  population dimension when `pop = TRUE`.

- ObsArr:

  Observed compositions.

- ExpArr:

  Predicted numbers the compositions are formed from (catch, discards or
  survey available numbers at age or length).

- UseArr:

  Indicator of the cells that are fit.

- ISSArr:

  Input sample size.

- WtArr:

  Multinomial weight.

- TypeMat:

  Composition type of each year and fleet `[n_yrs x n_fleets]`, see
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md).

- LikeTypeVec:

  Likelihood code of each fleet.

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

- comp_const_obs:

  Whether `addtocomp` is added to the observed proportions, see
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md)
  (default = `1`).

- do_internal_comp_osa:

  Whether to evaluate the data source from the OSA observation vectors
  with
  [`eval_comp_source_osa`](https://chengmatt.github.io/SPoRC/dev/reference/eval_comp_source_osa.md)
  (default = `FALSE`).

- tracked_discrete:

  Registered observation vector of the discrete likelihoods, only used
  for OSA residuals (default = `NULL`).

- tracked_continuous:

  Registered observation vector of the continuous likelihoods, only used
  for OSA residuals (default = `NULL`).

- seas_agg:

  Whether each fleet is fit to a total over seasons (`1`) or to its own
  season (`0`) (default = `0`).

## Value

`nLL_arr`, filled.
