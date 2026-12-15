# Composition likelihood for one-step-ahead residuals

Same as
[`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md),
but evaluated on the flat observation vector passed to
[`RTMB::oneStepPredict`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html),
for the multinomial, Dirichlet-multinomial and logistic normal
likelihoods (`Likelihood_Type` of `0` to `4`). For the logistic normal,
the observations are already transformed to log ratios (last fitted bin
dropped) by
[`pack_comp_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_comp_osa.md),
so only the expected values are transformed here.

## Usage

``` r
Get_Comp_Likelihoods_OSA(
  Exp,
  Obs,
  ISS,
  ln_theta,
  ln_theta_agg,
  LN_corr_pars = 0,
  LN_corr_pars_agg = 0,
  Comp_Type,
  Likelihood_Type,
  n_regions,
  n_model_bins,
  n_obs_bins,
  n_sexes,
  age_or_len,
  AgeingError,
  use,
  addtocomp,
  comp_bins = NULL
)
```

## Arguments

- Exp:

  Expected proportions `[n_regions x n_model_bins x n_sexes]`.

- Obs:

  Flat observation vector, already transformed for the logistic normal.

- ISS:

  Input sample size `[n_regions x n_sexes]`.

- ln_theta:

  Overdispersion or standard deviation `[n_regions x n_sexes]`, log
  scale.

- ln_theta_agg:

  Overdispersion or standard deviation of an aggregated composition, log
  scale.

- LN_corr_pars:

  Logistic normal correlation parameters `[n_regions x n_sexes x 3]`
  (default = `0`).

- LN_corr_pars_agg:

  Logistic normal correlation parameter of an aggregated composition
  (default = `0`).

- Comp_Type:

  Composition type. Options:

  - `0`: Aggregated across sexes and regions

  - `1`: Split by sex and region (no implicit sex or region ratio
    information)

  - `2`: Joint across sexes and split by region (implicit sex ratio
    information)

- Likelihood_Type:

  Composition likelihood. Options:

  - `0`: Multinomial

  - `1`: Dirichlet-multinomial

  - `2`: Logistic normal, independent bins

  - `3`: Logistic normal, AR(1) across bins

  - `4`: Logistic normal, AR(1) across bins and constant correlation
    across sexes (only with `Comp_Type = 2`)

  - `5`: Logistic normal with zeros dropped, independent bins

  - `6`: Logistic normal with zeros dropped, AR(1) across bins

  - `7`: Logistic normal with zeros dropped, AR(1) across bins and
    constant correlation across sexes (only with `Comp_Type = 2`)

- n_regions:

  Number of regions.

- n_model_bins:

  Number of model bins (ages or lengths).

- n_obs_bins:

  Number of observed bins.

- n_sexes:

  Number of sexes.

- age_or_len:

  Composition type: `0` for ages and `1` for lengths.

- AgeingError:

  Ageing error matrix `[n_model_bins x n_obs_bins]` for age
  compositions. For length compositions, either `NA` (model and observed
  bins are the same) or a matrix of the same dimensions that maps model
  length bins to coarser observed bins.

- use:

  Whether each region has observations (`0` or `1`).

- addtocomp:

  Constant added to compositions when zeros are present.

- comp_bins:

  Observed bins the composition is fit over (default = `NULL`, all
  bins). Observed and expected compositions are restricted to these bins
  and renormalized within them. Indices refer to observed bins (after
  ageing error or the length bin map), and for joint compositions
  (`Comp_Type = 2`) the bins are dropped from each sex. Logistic normal
  correlations are built over all observed bins before the restriction,
  so a gap in `comp_bins` still counts toward the AR(1) lag.

## Value

Negative log likelihood `[n_regions x n_sexes]`.
