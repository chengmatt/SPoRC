# Simulate age or length compositions

Draws compositions for one region, year, fleet, season and replicate.
The expected composition is mapped onto the observed bins first (through
ageing error for ages and the length bin map for lengths), so the draw
comes from the distribution the estimation model fits. Aggregated
compositions are drawn once, at the last region.

## Usage

``` r
simulate_comps(
  r,
  y,
  f,
  seas,
  sim,
  Exp,
  ISS = NULL,
  AgeingError,
  comp_like = NULL,
  ln_theta = NULL,
  corr_pars = NULL,
  ln_theta_agg = NULL,
  corr_pars_agg = NULL,
  comp_type = NULL,
  n_sexes,
  n_pop = NULL,
  n_regions,
  n_cat,
  Obs,
  pop_specific = FALSE,
  ISS_pop = NULL,
  pop_comp_like = NULL,
  pop_comp_type = NULL,
  ln_pop_theta = NULL,
  pop_corr_pars = NULL,
  ln_pop_theta_agg = NULL,
  pop_corr_pars_agg = NULL,
  age_or_len = 0,
  exp_seas = seas
)
```

## Arguments

- r, y, f, seas, sim:

  Region, year, fleet, season and replicate indices.

- Exp:

  Expected compositions
  `[n_pop x n_regions x n_yrs x n_seas x n_cat x n_sexes x n_fleets x n_sims]`.

- ISS:

  Input sample sizes
  `[n_regions x n_yrs x n_seas x n_sexes x n_fleets x n_sims]` (default
  = `NULL`). Read when `pop_specific = FALSE`.

- AgeingError:

  Ageing error `[n_yrs x n_ages x n_obs_ages x n_sims]`. For length
  compositions, the length bin map `[n_lens x n_obs_lens]`, or `NULL`
  when lengths are recorded on the model's bins.

- comp_like:

  Composition likelihood for each fleet `[n_fleets]` (default = `NULL`).
  Options:

  - `0`: Multinomial

  - `1`: Dirichlet-multinomial

  - `2`, `3`, `4`: Logistic-normal (iid, 1d AR1, 2d AR1)

  - `5`, `6`, `7`: Logistic-normal with empty bins dropped, with the
    variance divided by `ISS`

  - `999`: None

- ln_theta:

  Log overdispersion (Dirichlet-multinomial) or log sd (logistic-normal)
  `[n_regions x n_sexes x n_fleets]` (default = `NULL`).

- corr_pars:

  Logistic-normal correlation parameters, unconstrained
  `[n_regions x n_sexes x n_fleets x n_corr_pars]` (default = `NULL`).

- ln_theta_agg:

  `ln_theta` for aggregated compositions `[n_fleets]` (default =
  `NULL`).

- corr_pars_agg:

  `corr_pars` for aggregated compositions `[n_fleets]` (default =
  `NULL`).

- comp_type:

  Composition type `[n_yrs x n_fleets]`: `0` aggregated, `1` split by
  region and sex, `2` split by region and joint by sex, `999` none
  (default = `NULL`).

- n_sexes, n_pop, n_regions, n_cat:

  Model dimensions, where `n_cat` is the number of ages or lengths.

- Obs:

  Observed compositions, dimensioned as `Exp` with the observed bins in
  place of `n_cat`.

- pop_specific:

  Whether each population is drawn from its own inputs (default =
  `FALSE`).

- ISS_pop:

  Population-specific input sample sizes
  `[n_pop x n_regions x n_yrs x n_seas x n_sexes x n_fleets x n_sims]`
  (default = `NULL`). Read when `pop_specific = TRUE`.

- pop_comp_like:

  `comp_like` for population-specific compositions (default = `NULL`).

- pop_comp_type:

  `comp_type` for population-specific compositions (default = `NULL`).

- ln_pop_theta:

  `ln_theta` for population-specific compositions
  `[n_pop x n_regions x n_sexes x n_fleets]` (default = `NULL`).

- pop_corr_pars:

  `corr_pars` for population-specific compositions
  `[n_pop x n_regions x n_sexes x n_fleets x n_corr_pars]` (default =
  `NULL`).

- ln_pop_theta_agg:

  `ln_theta_agg` for population-specific compositions
  `[n_pop x n_fleets]` (default = `NULL`).

- pop_corr_pars_agg:

  `corr_pars_agg` for population-specific compositions
  `[n_pop x n_fleets]` (default = `NULL`).

- age_or_len:

  `0` for age compositions (ageing error) or `1` for length compositions
  (length bin map) (default = `0`).

- exp_seas:

  Seasons whose expected numbers are summed into the composition drawn
  in `seas` (default = `seas`). Every season for a data source reported
  as a year total.

## Value

`Obs` with the draws at `[r, y, seas, , , f, sim]`, or
`[p, r, y, seas, , , f, sim]` under `pop_specific = TRUE`.
