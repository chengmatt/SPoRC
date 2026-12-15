# Conventional tagging likelihood

Computes the negative log-likelihood of conventional tagging data,
looping over tag cohorts, recapture years, seasons, fleets and the
population, region, age and sex pools.

## Usage

``` r
get_conv_tag_likelihoods(
  n_conv_tag_cohorts,
  conv_tag_release_indicator,
  conv_tag_max_liberty,
  n_yrs,
  n_seas,
  conv_tag_mixing_period,
  n_fish_fleets,
  use_conv_fish_tagging,
  n_conv_tag_pop_pool,
  n_regions,
  n_conv_tag_age_pool,
  n_conv_tag_sex_pool,
  conv_tag_pop_pool,
  conv_tag_age_pool,
  conv_tag_sex_pool,
  conv_fish_tag_like,
  conv_fish_tag_nLL,
  obs_conv_tag_fish_recap,
  pred_conv_tag_fish_recap,
  addtotag,
  ln_conv_fish_tag_theta,
  conv_tagged_fish,
  zero_init = TRUE
)
```

## Arguments

- n_conv_tag_cohorts:

  Number of conventional tag cohorts.

- conv_tag_release_indicator:

  Release region, year and season of each cohort.

- conv_tag_max_liberty:

  Maximum years at liberty evaluated.

- n_yrs:

  Number of years.

- n_seas:

  Number of seasons.

- conv_tag_mixing_period:

  Number of seasons at liberty before tags are fit.

- n_fish_fleets:

  Number of fishery fleets.

- use_conv_fish_tagging:

  Whether each fleet has conventional tagging data (`0` or `1`).

- n_conv_tag_pop_pool:

  Number of population pools.

- n_regions:

  Number of regions.

- n_conv_tag_age_pool:

  Number of age pools.

- n_conv_tag_sex_pool:

  Number of sex pools.

- conv_tag_pop_pool:

  List of the populations in each pool.

- conv_tag_age_pool:

  List of the ages in each pool.

- conv_tag_sex_pool:

  List of the sexes in each pool.

- conv_fish_tag_like:

  Tag recapture likelihood: `0` = Poisson, `1` = negative binomial, `2`
  = multinomial (release conditioned), `3` = multinomial (recapture
  conditioned), `4` = Dirichlet-multinomial (release conditioned), `5` =
  Dirichlet-multinomial (recapture conditioned).

- conv_fish_tag_nLL:

  Negative log-likelihood array, filled here.

- obs_conv_tag_fish_recap:

  Observed recaptures.

- pred_conv_tag_fish_recap:

  Predicted recaptures.

- addtotag:

  Small constant added so that zeros can be fit.

- ln_conv_fish_tag_theta:

  Log overdispersion for the negative binomial and
  Dirichlet-multinomial.

- conv_tagged_fish:

  Numbers of tagged fish released.

- zero_init:

  Whether `conv_fish_tag_nLL` is set to zero first (default = `TRUE`).

## Value

Updated `conv_fish_tag_nLL`.
