# Apply population dynamics within a year

Runs the season loop for year `y`, with recruitment apportioned to later
seasons, movement, mortality, ageing into the next year, and the
spawning biomass quantities. The fished and unfished populations are
tracked together, and numbers before and after movement are stored in
`NAA_bef` and `NAA_aft`.

## Usage

``` r
apply_pop_dy(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`ZAA`, `NAA`, `NAA0`, `NAA_bef`, `NAA_aft`,
  `Total_Biom`, `SSB`, `Dynamic_SSB0` and `eff_SSB`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.

## Details

Note that under `rec_lag = 0`, recruitment depends on this year's own
spawning biomass, so
[`generate_recruitment`](https://chengmatt.github.io/SPoRC/dev/reference/generate_recruitment.md)
is called from here at `spawn_seas`, as in the estimation model.
