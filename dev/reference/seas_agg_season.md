# Season a fleet's year total is drawn into

A year total is kept in the season its use indicators name in the fit,
which
[`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
and
[`condition_closed_loop_simulations`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
pass to the operating model as `seas_agg_slot`. Without it, the total
goes in season 1.

## Usage

``` r
seas_agg_season(sim_env, data_name, y, n_fleets)
```

## Arguments

- sim_env:

  Simulation environment.

- data_name:

  Data source, such as `"Catch"` or `"FishAgeComps_pop"`.

- y:

  Year index.

- n_fleets:

  Number of fleets for the data source.

## Value

Season for each fleet `[n_fleets]`.
