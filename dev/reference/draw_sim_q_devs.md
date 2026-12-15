# Draw one replicate's catchability deviations and apply them

Called at the start of each replicate. Conditioning years keep the fit's
deviations, a cell drawn by a dsem keeps that value, and every other
year is drawn from the replicate's standard normals (`<prefix>_q_z` from
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)),
so a random walk or AR1 continues from the fit's last deviation. A fleet
with a dsem series is drawn whatever its own `<prefix>_q_model`. In a
self-test, cells the fit keeps fixed (`<prefix>_q_devs_est`) keep the
fit's value, and a random walk or AR1 starts at the fleet's first
estimated year.

## Usage

``` r
draw_sim_q_devs(sim, sim_env)
```

## Arguments

- sim:

  Replicate index.

- sim_env:

  Simulation environment.

## Value

Nothing. `sim_env$fish_q` and `sim_env$srv_q` are scaled by the
deviations, which are also stored.
