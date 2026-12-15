# Generate survey indices and compositions for a year

Computes survey index at age (`SrvIAA`) as \\N s e^{-t\_{srv} Z}\\, and
index at length (`SrvIAL`) when there is a size-age transition matrix.
Then draws observed survey indices (abundance or biomass, by
`srv_idx_type`) under their index likelihood, and age and length
compositions with
[`simulate_comps`](https://chengmatt.github.io/SPoRC/dev/reference/simulate_comps.md).

## Usage

``` r
generate_survey_comp_idx(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`SrvIAA`, `SrvIAL`, `TrueSrvIdx`, `ObsSrvIdx`,
  `ObsSrvAgeComps`, `ObsSrvLenComps` and their `_pop` versions).

## Value

`invisible(NULL)`. `sim_env` is modified in place.

## See also

[`simulate_comps`](https://chengmatt.github.io/SPoRC/dev/reference/simulate_comps.md),
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
