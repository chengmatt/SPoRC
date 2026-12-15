# State-space numbers at age penalty

Penalizes the innovations of the numbers at age state, \\\eta = \log N -
\log \hat{N}\\, where \\\hat{N}\\ is the deterministic prediction
(mortality and ageing) in `NAA_pred`. Only the iid form (`NAA_re = 1`)
allows a standard deviation that varies by cell. Under the correlated
forms, setup keeps one year and one age sd block, so one sd is used for
each population, region, season and sex. The season dimension keeps its
own sd under every form, except when `NAA_re_season = 1`.

## Usage

``` r
Get_NAA_state_penalty(
  ln_NAA,
  NAA_pred,
  sigmaNAA,
  naa_re_ages,
  naa_re_yrs,
  naa_re_seas,
  NAA_re = 1,
  NAA_pe_pars = NULL,
  bias_correct = 0,
  map_ln_NAA = NULL,
  NAA_re_region = 0,
  NAA_region_corr_pars = NULL,
  NAA_re_pop = 0,
  NAA_pop_corr_pars = NULL,
  NAA_re_sex = 0,
  NAA_sex_corr_pars = NULL,
  NAA_re_season = 0,
  NAA_season_corr_pars = NULL,
  naa_re_where = NULL
)
```

## Arguments

- ln_NAA:

  Numbers at the start of each season
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, log scale.

- NAA_pred:

  Deterministic prediction, the same dimensions as `ln_NAA`.

- sigmaNAA:

  Process error sd of each cell, the same dimensions as `ln_NAA`.

- naa_re_ages:

  Ages where the state is turned on.

- naa_re_yrs:

  Years where the state is turned on. Indices past `dim(NAA_pred)[3]`
  are projection years (`n_proj_yrs_devs`), whose cells hold the
  innovation itself.

- naa_re_seas:

  Seasons where the state is turned on. Season one alone is the annual
  state, with numbers deterministic between seasons.

- NAA_re:

  Structure over ages and years (default = `1`). Options:

  - `1`: iid

  - `2`: AR(1) over ages

  - `3`: AR(1) over years, with ages independent

  - `4`: Separable AR(1) over ages and years

  - `5`: 3D GMRF, conditional variance

  - `6`: 3D GMRF, marginal variance

- NAA_pe_pars:

  Correlation parameters by age, year and cohort
  `[n_pop x n_regions x 3 x n_sexes]`, unconstrained (default = `NULL`).
  Not used when `NAA_re = 1`.

- bias_correct:

  Whether to bias-correct the innovations by half their marginal
  variance, so the expected numbers at age match the deterministic
  prediction (default = `0`).

- map_ln_NAA:

  Map of `ln_NAA`, `NA` where a cell is left out of this penalty
  (default = `NULL`, every cell penalized).

- NAA_re_region:

  Structure across regions (default = `0`): `0` independent, `1`
  unstructured.

- NAA_region_corr_pars:

  Unstructured region correlation parameters
  `[n_pop x n_regions(n_regions - 1)/2 x n_sexes]` (default = `NULL`).

- NAA_re_pop:

  Structure across populations (default = `0`): `0` independent, `1`
  unstructured.

- NAA_pop_corr_pars:

  Unstructured population correlation parameters, one per pair (default
  = `NULL`).

- NAA_re_sex:

  Structure across sexes (default = `0`): `0` independent, `1`
  unstructured.

- NAA_sex_corr_pars:

  Unstructured sex correlation parameters, one per pair (default =
  `NULL`).

- NAA_re_season:

  Structure across the seasons where the state is turned on (default =
  `0`): `0` independent, `1` unstructured.

- NAA_season_corr_pars:

  Unstructured season correlation parameters
  `[n_pop x n_k(n_k - 1)/2 x n_sexes]`, over the \\n_k\\ seasons where
  the state is turned on (default = `NULL`).

- naa_re_where:

  Whether the state is turned on in each population and region (`0` or
  `1`) `[n_pop x n_regions]` (default = `NULL`, everywhere). A cell
  cannot be turned off when the state is correlated across regions or
  populations.

## Value

Negative log likelihood (scalar).
