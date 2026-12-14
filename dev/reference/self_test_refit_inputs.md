# One replicate's data and parameters for its refit

The fit's data with replicate `i`'s simulated observations in place of
the real ones, its priors set by
[`self_test_priors`](https://chengmatt.github.io/SPoRC/dev/reference/self_test_priors.md),
its data weights at one and its observation error at what the operating
model drew with. The sequential and parallel paths of
[`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
both build each refit from it.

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

  Replicate.

- data, parameters:

  The fit's data and parameter lists.

- prior_means:

  Where the refit's priors are centered, as in
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md).

- views:

  Each replicate's report and parameters, from
  [`sim_draw_views`](https://chengmatt.github.io/SPoRC/dev/reference/sim_draw_views.md).

- sim_obj:

  Simulated data, from
  [`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md).

- sim_list:

  The simulation list the operating model ran from.

## Value

List with `data` and `pars` for
[`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md).
