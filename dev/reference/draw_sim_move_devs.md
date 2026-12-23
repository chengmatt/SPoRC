# Draw movement deviations for every replicate and rebuild movement

The first `n_cond_yrs` years keep the fit's deviations (or the
replicate's own draw under a joint self-test), and later years are drawn
from the process the estimation model penalizes, with an AR1 over ages
where that dimension is `"ar1"`, an unstructured correlation across
populations, seasons or sexes where a dimension is `"us"`, and
independent otherwise. An AR1 over years continues from the last
conditioned year, and with no conditioned years the whole series is
drawn from its stationary distribution. One value is drawn per block of
each dimension, as the estimation model's map shares them, and cells the
map fixes stay at zero. Movement is then rebuilt with
[`derive_sim_movement`](https://chengmatt.github.io/SPoRC/dev/reference/derive_sim_movement.md).

## Usage

``` r
draw_sim_move_devs(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with what
  [`Setup_Sim_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Movement.md)
  stored, `n_yrs`, `n_sims` and `n_cond_yrs` (`NULL` or `0` draws every
  year).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
