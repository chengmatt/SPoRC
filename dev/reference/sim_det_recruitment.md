# Deterministic recruitment for a year

Recruitment from the stock-recruitment curve, before deviations, at the
spawning biomass in `SSB_vals`. This lets the recruits from a trial F's
spawning biomass be computed without running the year.

## Usage

``` r
sim_det_recruitment(y, sim, sim_env, SSB_vals)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`sbpr_table_cache`).

- SSB_vals:

  Spawning biomass `[n_pop x n_regions x n_yrs]`.

## Value

Deterministic recruitment `[n_pop x n_regions]`.
