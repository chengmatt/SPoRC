# Conditional age-at-length likelihood

Computes the negative log-likelihood of conditional age-at-length (CAAL)
data for one year, season and fleet. A CAAL observation is the age
composition of the fish sampled from one length bin, so each length bin
is treated as its own age composition and evaluated with
[`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md).

## Usage

``` r
Get_CAAL_Likelihoods(
  Exp,
  Obs,
  ISS,
  Wt_Mltnml,
  ln_theta,
  ln_theta_agg,
  Comp_Type,
  Likelihood_Type,
  n_regions,
  n_lens,
  n_model_bins,
  n_obs_bins,
  n_sexes,
  AgeingError,
  use,
  addtocomp,
  comp_bins = NULL,
  comp_const_obs = 1
)
```

## Arguments

- Exp:

  Expected numbers at length and age (from `Fish_caal`,
  `Fish_caal_discard` or `Srv_caal`)
  `[n_regions x n_lens x n_model_bins x n_sexes]`.

- Obs:

  Observed CAAL counts or proportions
  `[n_regions x n_lens x n_obs_bins x n_sexes]`.

- ISS:

  Input sample size `[n_regions x n_lens x n_sexes]`. This is the number
  aged within the length bin, not the number measured.

- Wt_Mltnml:

  Multinomial weights `[n_regions x n_lens x n_sexes]`.

- ln_theta:

  Log overdispersion for the Dirichlet-multinomial
  `[n_regions x n_sexes]`. One value per region and sex is shared across
  length bins, since the bins come from one length-stratified sample.

- ln_theta_agg:

  Log overdispersion used when `Comp_Type = 0`.

- Comp_Type:

  Composition structure, as in
  [`Get_Comp_Likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Comp_Likelihoods.md):
  `0` = aggregated, `1` = split by region and sex, `2` = joint across
  sexes and split by region.

- Likelihood_Type:

  Likelihood: `0` = multinomial, `1` = Dirichlet-multinomial. No other
  families are supported for CAAL data.

- n_regions:

  Number of regions.

- n_lens:

  Number of length bins.

- n_model_bins:

  Number of model age bins.

- n_obs_bins:

  Number of observed age bins.

- n_sexes:

  Number of sexes.

- AgeingError:

  Ageing error matrix from model ages to observed ages.

- use:

  Whether each cell is used (`1`) or ignored (`0`)
  `[n_regions x n_lens]`. A length bin with no aged fish in any region
  is skipped.

- addtocomp:

  Small constant added to the compositions so that zeros can be fit.

- comp_bins:

  Observed age bins the composition is fit over (default = `NULL`, all
  bins). The same bins are used at every length, and refer to observed
  ages (after ageing error).

- comp_const_obs:

  Whether `addtocomp` is added to the observed proportions that weight
  the multinomial (default = `1`).

## Value

Negative log-likelihood `[n_regions x n_lens x n_sexes]`. Length bins
with no observations stay at zero.
