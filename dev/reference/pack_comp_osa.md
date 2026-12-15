# Pack observed compositions into one vector for OSA residuals

Builds the flat observation vector for
[`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html),
ordered with region fastest and population outermost. Discrete
likelihoods are packed as counts (the multinomial as
`round(prop * ISS * Wt)` and the Dirichlet-multinomial as
`round(prop * ISS)`). The logistic normal is packed as additive log
ratios (after adding `addtocomp` and renormalizing), with the last bin
as the reference and dropped, since the observations cannot be changed
after they are registered.

## Usage

``` r
pack_comp_osa(
  ObsArr,
  ISSArr,
  WtArr,
  UseArr,
  TypeMat,
  LikeTypeVec,
  n_yrs,
  n_seas,
  n_fleets,
  n_sexes,
  addtocomp,
  family = "discrete",
  pop = FALSE,
  n_pop = 1,
  return_labels = FALSE,
  BinsArr = NULL
)
```

## Arguments

- ObsArr:

  Observed proportions or counts.

- ISSArr:

  Input sample sizes.

- WtArr:

  Multinomial weights.

- UseArr:

  Indicator of the regions with observations.

- TypeMat:

  Composition type (`0`, `1` or `2`), see
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md).

- LikeTypeVec:

  Likelihood code of each fleet.

- n_yrs, n_seas, n_fleets, n_sexes:

  Model dimensions.

- addtocomp:

  Constant added to the proportions before they are normalized.

- family:

  Likelihood family to pack (default = `"discrete"`). `"discrete"` is
  the multinomial and Dirichlet-multinomial, while `"continuous"` is the
  logistic normal.

- pop:

  Whether the arrays have a leading population dimension (default =
  `FALSE`).

- n_pop:

  Number of populations (default = `1`).

- return_labels:

  Whether to also return a data frame labeling each element (population,
  region, year, season, fleet, sex, bin, composition type, likelihood
  type, family and last in group), used to label residuals in
  [`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
  (default = `FALSE`).

- BinsArr:

  Bins each fleet is fit over `[n_obs_bins x n_fleets]`, `0` or `1`
  (default = `NULL`, all bins). Must be the same array given to
  [`eval_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/eval_comp_osa.md).

## Value

The observation vector or, when `return_labels = TRUE`, a list with
`vec` and `labels`. `NULL` when no fleet uses this family.
