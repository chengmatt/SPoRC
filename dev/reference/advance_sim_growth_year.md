# Advance one replicate's cohort growth by a year

Runs the fit's
[`Get_Growth_Year`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth_Year.md)
at this replicate's deviations and its own numbers at age at the start
of the year. Called from
[`run_annual_cycle`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)
before anything else in the year, as in the estimation model.

## Usage

``` r
advance_sim_growth_year(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment with `growth_state` from
  [`derive_sim_growth`](https://chengmatt.github.io/SPoRC/dev/reference/derive_sim_growth.md).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
