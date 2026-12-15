# Generate recruitment for a year

Multiplies deterministic recruitment from
[`sim_det_recruitment`](https://chengmatt.github.io/SPoRC/dev/reference/sim_det_recruitment.md)
by the year's deviations from
[`draw_sim_rec_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_rec_devs.md),
apportions it across sexes and seasons, and writes it into age 1 of
`NAA` and `NAA0`. A `Rec_input` covering year `y` is used instead, with
its deviation backed out.

## Usage

``` r
generate_recruitment(y, sim, sim_env, seas = 1)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`ln_RecDevs`, `Rec`, `NAA` and `NAA0`).

- seas:

  Season recruitment first enters (default = `1`). Under `rec_lag = 0`,
  this is called with `seas = spawn_seas`, the first season this year's
  own spawning biomass is known (see
  [`apply_pop_dy`](https://chengmatt.github.io/SPoRC/dev/reference/apply_pop_dy.md)).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
