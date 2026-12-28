# Draw the deviations of the population recruitment proportions

Draws every year after the conditioning years for all replicates. In a
self-test, cells the fit keeps fixed (`rec_pop_prop_devs_est`) keep the
fit's value, and a random walk or AR1 starts at the first estimated
year.

## Usage

``` r
draw_sim_rec_pop_prop_devs(sim_env)
```

## Arguments

- sim_env:

  Simulation environment, modified in place.

## Value

`invisible(NULL)`. Sets `rec_pop_prop_devs`
`[(n_pop - 1) x n_yrs x n_sims]`.
