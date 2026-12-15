# Spawning biomass quantities for one year

Slices the operating model's state at year `y`, the spawning season and
replicate `sim`, and passes it to
[`biom_at_spawn`](https://chengmatt.github.io/SPoRC/dev/reference/biom_at_spawn.md),
which the estimation model and projections also use.

## Usage

``` r
compute_biom_y_sim(y, seas, sim, sim_env, NAA_s = NULL, ZAA_s = NULL)
```

## Arguments

- y:

  Year index.

- seas:

  Season index (the spawning season).

- sim:

  Replicate index.

- sim_env:

  Simulation environment.

- NAA_s:

  Numbers at age `[n_pop x n_regions x 1 x 1 x n_ages x n_sexes]` to use
  in place of the stored ones, for a trial F (default = `NULL`, read
  from `sim_env`).

- ZAA_s:

  Total mortality at age, dimensioned as `NAA_s`, for a trial F (default
  = `NULL`, read from `sim_env`).

## Value

List of `Total_Biom_y`, `SSB_y`, `Dynamic_SSB0_y` and `eff_SSB_y`.
