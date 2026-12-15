# One cell's standardized at-age residuals

One cell's standardized at-age residuals

## Usage

``` r
at_age_cell_std_resid(sim_env, data_source, r, y, seas, f, sim, p = NULL)
```

## Arguments

- sim_env:

  Simulation environment.

- data_source:

  `"CatchAA"`, `"DiscardAA"` or `"SrvIdxAA"`, or their `_pop` versions.

- r, y, seas, f, sim:

  Region, year, season, fleet and replicate indices.

- p:

  Population index, for a population-specific data source (default =
  `NULL`, the aggregated one).

## Value

Residuals `[n_obs_ages x n_sexes]`, or `NULL` for a fleet whose ages are
drawn independently.
