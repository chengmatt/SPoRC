# Rebuild movement for every replicate from its deviations

Runs the fit's
[`Get_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Movement.md)
at each replicate's `move_devs` and writes the movement matrix (and the
rate matrix under continuous movement).

## Usage

``` r
derive_sim_movement(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with `move_args` from
  [`Setup_Sim_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Movement.md)
  or `dsem_move_args` from
  [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md),
  and `move_devs` with replicates last.

## Value

`invisible(NULL)`. `sim_env` is modified in place.
