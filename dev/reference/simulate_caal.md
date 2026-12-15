# Simulate conditional age-at-length observations

Draws one age composition per length bin from the fleet's numbers at
length and age, summed over populations and read through the fleet's
ageing error. The draw for length bin \\l\\ is a multinomial (or
Dirichlet-multinomial) of `ISS[l]` fish across observed ages, which is
the conditional \\P(a \mid l)\\ the estimation model fits. Composition
types follow
[`simulate_comps`](https://chengmatt.github.io/SPoRC/dev/reference/simulate_comps.md).

## Usage

``` r
simulate_caal(
  r,
  y,
  f,
  seas,
  sim,
  Joint,
  ISS,
  AgeingError,
  comp_like,
  ln_theta,
  ln_theta_agg,
  comp_type,
  n_sexes,
  n_regions,
  n_lens,
  Obs,
  CAAL_LenBinMap = NULL
)
```

## Arguments

- r, y, f, seas, sim:

  Region, year, fleet, season and replicate indices.

- Joint:

  Numbers at length and age for this year, season and replicate
  `[n_pop x n_regions x n_lens x n_ages x n_sexes]`.

- ISS:

  Number of fish aged in each length row
  `[n_regions x n_yrs x n_seas x n_caal_lens x n_sexes x n_fleets x n_sims]`.
  A zero skips the row.

- AgeingError:

  Ageing error `[n_yrs x n_ages x n_obs_ages x n_sims]`.

- comp_like:

  Likelihood for each fleet: `0` multinomial, `1` Dirichlet-multinomial,
  `999` none.

- ln_theta:

  Dirichlet-multinomial log overdispersion
  `[n_regions x n_sexes x n_fleets]`.

- ln_theta_agg:

  `ln_theta` for aggregated compositions `[n_fleets]`.

- comp_type:

  Composition type `[n_yrs x n_fleets]`, as in
  [`simulate_comps`](https://chengmatt.github.io/SPoRC/dev/reference/simulate_comps.md).

- n_sexes, n_regions, n_lens:

  Model dimensions.

- Obs:

  Observed conditional age-at-length
  `[n_regions x n_yrs x n_seas x n_caal_lens x n_obs_ages x n_sexes x n_fleets x n_sims]`.

- CAAL_LenBinMap:

  Indicator matrix `[n_lens x n_caal_lens]` of the model length bins
  each length row covers (default = `NULL`, one row per model bin).

## Value

The updated `Obs`.
