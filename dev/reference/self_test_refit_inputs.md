# Data and parameters for one replicate's refit

The fit's data with replicate `i`'s simulated observations, priors set
by
[`self_test_priors`](https://chengmatt.github.io/SPoRC/dev/reference/self_test_priors.md),
data weights set to 1 and observation error set to what the operating
model used. Used by both the sequential and parallel runs of
[`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md).

## Usage

``` r
self_test_refit_inputs(
  i,
  data,
  parameters,
  prior_means,
  views,
  sim_obj,
  sim_list
)
```

## Arguments

- i:

  Replicate index.

- data:

  Data list from the fitted model.

- parameters:

  Parameter list from the fitted model.

- prior_means:

  Where the refit's priors are centered, as in
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md).

- views:

  Each replicate's report and parameters, from
  [`sim_draw_views`](https://chengmatt.github.io/SPoRC/dev/reference/sim_draw_views.md).

- sim_obj:

  Simulated data from
  [`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md).

- sim_list:

  Simulation list the operating model was run from.

## Value

List with `data` and `pars` for
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).
