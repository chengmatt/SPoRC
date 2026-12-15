# Pack one composition data source for OSA residuals

Builds the two observation vectors for
[`oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html), one
for fleets with a discrete likelihood and one for fleets with a
continuous likelihood (either is `NULL` when no fleet uses that family).
The vectors are registered with
[`OBS`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html) where this
function is called, since `OBS` names each observation after the
variable it is called on, which
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
uses to find each data source.

## Usage

``` r
pack_comp_source_osa(
  ObsArr,
  ISSArr,
  WtArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  comp_bins_spec,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  n_pop = 1,
  pop = FALSE,
  addtocomp = 0,
  do_internal_comp_osa = FALSE
)
```

## Arguments

- ObsArr:

  Observed compositions.

- ISSArr:

  Input sample size.

- WtArr:

  Multinomial weight.

- UseArr:

  Indicator of the cells that are fit.

- TypeMat:

  Composition type of each year and fleet `[n_yrs x n_fleets]`, see
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md).

- LikeTypeVec:

  Likelihood code of each fleet.

- comp_bins_spec:

  Bins each fleet is fit over `[n_obs_bins x n_fleets]`, `0` or `1`. All
  ones fits every bin.

- n_yrs:

  Number of years.

- n_seas:

  Number of seasons.

- n_fleets:

  Number of fleets.

- n_sexes:

  Number of sexes.

- n_pop:

  Number of populations.

- pop:

  Whether this is a population-specific data source, with a leading
  population dimension (default = `FALSE`).

- addtocomp:

  Constant added to compositions (default = `0`).

- do_internal_comp_osa:

  Whether to evaluate the data source from the OSA observation vectors
  with
  [`eval_comp_source_osa`](https://chengmatt.github.io/SPoRC/dev/reference/eval_comp_source_osa.md)
  (default = `FALSE`).

## Value

A list with `discrete` and `continuous`.
