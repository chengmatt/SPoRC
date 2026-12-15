# Simulate conventional tag recaptures for fishery fleets

Draws observed recaptures for one liberty, season and cohort cell from
the predicted recaptures. Dimensions not in `tag_recaptures_attr` are
summed and written into index 1. The release-conditioned forms add a
not-recaptured bin before the draw and remove it after, and the
recovery-conditioned forms condition on the total predicted recaptures.

## Usage

``` r
simulate_conv_tag_fish_recaptures(
  conv_fish_tag_like,
  tag_recaptures_attr,
  conv_tagged_fish,
  pred_conv_tag_fish_recap,
  obs_conv_tag_fish_recap,
  ln_conv_fish_tag_theta,
  ry,
  rseas,
  tc,
  sim,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  n_fish_fleets,
  tag_pools = NULL,
  tag_fleets = NULL
)
```

## Arguments

- conv_fish_tag_like:

  Likelihood code: `0` Poisson, `1` negative binomial, `2`
  release-conditioned multinomial, `3` recovery-conditioned multinomial,
  `4` release-conditioned Dirichlet-multinomial, `5`
  recovery-conditioned Dirichlet-multinomial.

- tag_recaptures_attr:

  Dimensions resolved in the recapture likelihood, from `"p"`, `"a"` and
  `"s"` joined by underscores. Region and fleet are always resolved.

- conv_tagged_fish:

  Tagged fish released
  `[n_conv_tag_cohorts x n_pop x n_ages x n_sexes x n_sims]`, the sample
  size for the release-conditioned forms.

- pred_conv_tag_fish_recap:

  Predicted recaptures
  `[conv_tag_max_liberty x n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets x n_sims]`.

- obs_conv_tag_fish_recap:

  Observed recaptures, dimensioned as `pred_conv_tag_fish_recap`.

- ln_conv_fish_tag_theta:

  Log overdispersion. The negative binomial size is
  `exp(ln_conv_fish_tag_theta)`, and the Dirichlet-multinomial
  concentration is `exp(ln_conv_fish_tag_theta) * N * p`. Not used by
  the Poisson and multinomial.

- ry, rseas, tc, sim:

  Years at liberty, recovery season, tag cohort and replicate indices.

- n_pop, n_regions, n_ages, n_sexes, n_fish_fleets:

  Model dimensions.

- tag_pools:

  List of the population, age and sex groups the estimation model pools
  recaptures over (`conv_tag_pop_pool` and the others) (default =
  `NULL`, each cell drawn on its own). Under the negative binomial, a
  group with more than one resolved level is drawn once, into the
  group's first level.

- tag_fleets:

  Fleets whose recaptures the estimation model fits
  (`use_conv_fish_tagging = 1`) (default = `NULL`, all fleets). The
  recovery-conditioned forms draw their total over these fleets only.

## Value

`obs_conv_tag_fish_recap` with the draws filled in at
`[ry, rseas, tc, , , , , , sim]`, with summed dimensions at index 1.
