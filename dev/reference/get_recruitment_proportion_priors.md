# Priors on recruitment apportionment and stray rates

Combines the Dirichlet priors on the regional and seasonal apportionment
of recruitment and the beta prior on stray rates, which all go into
`rec_prop_nLL`.

## Usage

``` r
get_recruitment_proportion_priors(
  use_rec_region_prop_prior,
  rec_region_prop_prior,
  rec_region_prop,
  use_rec_seas_prop_prior,
  use_fixed_rec_seas_prop,
  rec_seas_prop_prior,
  rec_seas_prop,
  rec_lag,
  spawn_seas,
  n_seas,
  use_stray_rate_prior,
  stray_rate_prior,
  stray_rate_pars,
  prior_jacobian = 0,
  rec_region_jacobian_props = NULL,
  rec_seas_jacobian_props = NULL,
  stray_jacobian_rows = NULL,
  use_rec_pop_prop_prior = 0,
  rec_pop_prop_prior = NULL,
  rec_pop_prop = NULL,
  rec_pop_jacobian_props = NULL
)
```

## Arguments

- use_rec_region_prop_prior:

  Whether to use the regional apportionment prior (`0` or `1`).

- rec_region_prop_prior:

  Data frame with columns `pop` and `alpha` (a list column of Dirichlet
  concentration vectors).

- rec_region_prop:

  Regional apportionment of recruitment `[n_pop x n_regions]`.

- use_rec_seas_prop_prior:

  Whether to use the seasonal apportionment prior (`0` or `1`).

- use_fixed_rec_seas_prop:

  Whether seasonal apportionment is fixed (`0` or `1`). The seasonal
  prior is not used when it is fixed.

- rec_seas_prop_prior:

  Data frame with columns `pop` and `alpha` (a list column of Dirichlet
  concentration vectors).

- rec_seas_prop:

  Seasonal apportionment of recruitment `[n_pop x n_seas]`.

- rec_lag, spawn_seas, n_seas:

  Recruitment lag, spawning season and number of seasons, used to drop
  seasons with no recruits (age-0 recruits before spawning) from the
  seasonal prior.

- use_stray_rate_prior:

  Whether to use the stray rate prior (`0` or `1`).

- stray_rate_prior:

  Data frame with columns `pop`, `block`, `mu` (prior mean, natural
  scale) and `sd` (prior sd, natural scale).

- stray_rate_pars:

  Stray rate parameters `[n_pop x n_blocks]`, logit scale.

- prior_jacobian:

  Whether to add the log Jacobian of the multinomial logit to each
  Dirichlet row and of the scaled logit to each stray rate row (default
  = `0`), see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

- rec_region_jacobian_props:

  For each regional apportionment row, whether the logit of each region
  is estimated (`0` or `1`), from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md)
  (default = `NULL`, all estimated).

- rec_seas_jacobian_props:

  The same for each seasonal apportionment row, over the seasons in the
  prior (default = `NULL`).

- stray_jacobian_rows:

  Whether each stray rate row adds the Jacobian (`0` or `1`), so it is
  added once per estimated parameter (default = `NULL`, every row).

- use_rec_pop_prop_prior, rec_pop_prop_prior:

  Whether the proportions of the recruits by population have a Dirichlet
  prior (`0` or `1`), and its concentration by population `[n_pop]`
  (default = `0` and `NULL`).

- rec_pop_prop:

  Proportion of the recruits in each population `[n_pop]`.

- rec_pop_jacobian_props:

  Which of those proportions have an estimated logit, for the Jacobian
  (default = `NULL`, all but the first).

## Value

Negative log likelihood, summed over the four priors.
