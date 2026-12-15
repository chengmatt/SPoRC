# Generate fishery catch, compositions and indices for a year

Computes retained and dead discard catch at age (and at length when
there is a size-age transition matrix) for every population, region,
season and fleet. Then draws observed catch and discards with lognormal
error, fishery indices under their index likelihood, and retained and
discard compositions with
[`simulate_comps`](https://chengmatt.github.io/SPoRC/dev/reference/simulate_comps.md).
Composition draws are skipped where `Fmort = 0`, and discard
compositions also where retention is 1 at every age. Under an
`"F_pattern"` fill of fishery input sample sizes (see
[`condition_closed_loop_simulations`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)),
the year's input sample size is predicted from its F with
[`predict_sim_fish_iss_fmort`](https://chengmatt.github.io/SPoRC/dev/reference/predict_sim_fish_iss_fmort.md).

## Usage

``` r
generate_fishery_catch_comp_idx(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`CAA`, `DAA`, `CAL`, `DAL`, the true and observed
  catch, discards, indices and compositions, and their input sample
  sizes).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
