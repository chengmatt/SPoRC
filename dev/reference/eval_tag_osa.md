# Evaluate the conventional tag likelihood for OSA residuals

Evaluates the negative log-likelihood of one tag likelihood family from
the observation vector built by
[`pack_tag_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_tag_osa.md),
in the same order. As in the fitted likelihood, the
Dirichlet-multinomial total is the number of tags released for the
release-conditioned forms (`2` and `4`) and the number recaptured for
the recapture-conditioned forms (`3` and `5`). Both totals come from the
data (`tagged_fish` and `obs_recap`) rather than the observation vector.

## Usage

``` r
eval_tag_osa(
  nLL_arr,
  tracked,
  family,
  like_type,
  pred_recap,
  obs_recap,
  tagged_fish,
  conv_tag_release_indicator,
  conv_tag_max_liberty,
  n_conv_tag_cohorts,
  n_yrs,
  n_seas,
  n_regions,
  n_fish_fleets,
  n_pop_pool,
  n_age_pool,
  n_sex_pool,
  pop_pool,
  age_pool,
  sex_pool,
  use_fish_tagging,
  conv_tag_mixing_period,
  addtotag,
  ln_theta = 0,
  zero_init = TRUE
)
```

## Arguments

- nLL_arr:

  Negative log-likelihood array, filled here.

- tracked:

  Observation vector from
  [`pack_tag_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_tag_osa.md).

- family:

  Likelihood family, `"count"` or `"comp"`.

- like_type:

  Tag likelihood code (`0` to `5`, see
  [`get_conv_tag_likelihoods`](https://chengmatt.github.io/SPoRC/dev/reference/get_conv_tag_likelihoods.md)).

- pred_recap:

  Predicted recaptures.

- obs_recap:

  Observed recaptures, used for which cells are packed and for the
  recapture total under `like_type = 5`.

- tagged_fish:

  Numbers of tagged fish released.

- conv_tag_release_indicator:

  Release region, year and season of each cohort.

- conv_tag_max_liberty:

  Maximum years at liberty evaluated.

- n_conv_tag_cohorts:

  Number of conventional tag cohorts.

- n_yrs:

  Number of years.

- n_seas:

  Number of seasons.

- n_regions:

  Number of regions.

- n_fish_fleets:

  Number of fishery fleets.

- n_pop_pool:

  Number of population pools.

- n_age_pool:

  Number of age pools.

- n_sex_pool:

  Number of sex pools.

- pop_pool:

  List of the populations in each pool.

- age_pool:

  List of the ages in each pool.

- sex_pool:

  List of the sexes in each pool.

- use_fish_tagging:

  Whether each fleet has tagging data (`0` or `1`).

- conv_tag_mixing_period:

  Number of seasons at liberty before tags are fit.

- addtotag:

  Small constant that raises the floor under the predicted recaptures.
  Can be `0`, since a floor of `1e-10` is always kept under the cells
  that are packed.

- ln_theta:

  Log overdispersion for the negative binomial and Dirichlet-multinomial
  (default = `0`).

- zero_init:

  Whether `nLL_arr` is set to zero first (default = `TRUE`).

## Value

Updated `nLL_arr`.

## Details

A cell with no recaptures where the predicted recaptures are exactly
zero is not evaluated, since
[`pack_tag_osa`](https://chengmatt.github.io/SPoRC/dev/reference/pack_tag_osa.md)
does not pack it.
