# Draw one at-age data source for one region, year, season and fleet

Draws an at-age observation as the estimation model reads it: summed
over the regions and sexes the fleet reports together, read through the
fleet's ageing error onto the observed ages, with the fleet's own
likelihood and sd. A data source summed over regions is one value, so it
is only drawn at region 1.

## Usage

``` r
sim_at_age_cell(
  numbers,
  weight,
  use,
  se,
  ln_sigma,
  type_code,
  like_code,
  form_code,
  use_weight,
  r,
  ageing_error = NULL,
  bias_correct_oe = 0,
  std_resid = NULL
)
```

## Arguments

- numbers:

  Quantity at model age for this year, season and fleet
  `[n_pop x n_regions x n_ages x n_sexes]`.

- weight:

  Weight at age, dimensioned as `numbers`. Only read when
  `use_weight = TRUE`.

- use:

  Use indicators `[n_regions x n_obs_ages x n_sexes]`.

- se:

  Reported standard errors, dimensioned as `use`.

- ln_sigma:

  Observation error sd, log scale `[n_obs_ages x n_sexes]`.

- type_code:

  Aggregation code: `0` aggregated, `1` split by region, `2` split by
  sex, `3` split by region and sex.

- like_code:

  Likelihood code: `0` lognormal, `1` normal.

- form_code:

  Observation error code: `0` the estimated sd alone, `1` the reported
  SE alone, `2` additive, `3` in quadrature.

- use_weight:

  Whether the observation is in weight.

- r:

  Region index.

- ageing_error:

  Ageing error matrix for this year and fleet `[n_ages x n_obs_ages]`
  (default = `NULL`, the identity).

- bias_correct_oe:

  Whether a lognormal observation is drawn at its mean (`1`) or median
  (`0`), matching the same setting in the estimation model (default =
  `0`).

- std_resid:

  Standardized residuals `[n_obs_ages x n_sexes]` from
  [`draw_sim_at_age_corr`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_at_age_corr.md)
  for a fleet with correlated ages, scaled here by each age's sd
  (default = `NULL`, each age drawn independently).

## Value

List with `true` and `obs`, both `[n_obs_ages x n_sexes]`, with `NA`
where nothing was drawn.
