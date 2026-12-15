# Composition likelihood for one year and fleet

Returns the negative log likelihood of age or length composition data
for one year and fleet, after applying ageing error (or the length bin
map) and aggregating the expected composition as `Comp_Type` requires.

## Usage

``` r
Get_Comp_Likelihoods(
  Exp,
  Obs,
  ISS,
  Wt_Mltnml,
  ln_theta_agg,
  ln_theta,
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
  comp_bins = NULL,
  comp_const_obs = 1
)
```

## Arguments

- Exp:

  Expected composition `[n_regions x n_model_bins x n_sexes]` (e.g.,
  predicted catch at age).

- Obs:

  Observed composition `[n_regions x n_obs_bins x n_sexes]`.

- ISS:

  Input sample size `[n_regions x n_sexes]`.

- Wt_Mltnml:

  Multinomial weight on the input sample size `[n_regions x n_sexes]`.

- ln_theta_agg:

  Overdispersion (Dirichlet-multinomial) or standard deviation (logistic
  normal) of an aggregated composition (`Comp_Type = 0`), log scale.

- ln_theta:

  Overdispersion or standard deviation of split and joint compositions
  `[n_regions x n_sexes]`, log scale.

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

- comp_const_obs:

  Whether `addtocomp` is added to the observed proportions in the
  multinomial and Dirichlet-multinomial (default = `1`). `1` gives a
  likelihood whose maximum is at the observed proportions, while `0`
  uses the raw observed proportions. For the Dirichlet-multinomial, `1`
  can bias \\\theta\\ upward when many bins are empty (e.g., conditional
  age at length), so `0` should be used there.

## Value

Negative log likelihood `[n_regions x n_sexes]`. An aggregated
composition is in the first element, and a joint composition in the
first sex.
