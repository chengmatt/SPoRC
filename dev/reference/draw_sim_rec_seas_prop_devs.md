# Draw the deviations of the seasonal recruitment proportions

Draws every year after the conditioning years for all replicates, and
puts them on the seasonal proportions, which then have a year dimension.
In a self-test, cells the fit keeps fixed (`rec_seas_prop_devs_est`)
keep the fit's value, and a random walk or AR1 starts at the first
estimated year.

## Usage

``` r
draw_sim_rec_seas_prop_devs(sim_env)
```

## Arguments

- sim_env:

  Simulation environment, modified in place.

## Value

`invisible(NULL)`. Sets `rec_seas_prop_devs` and `rec_seas_prop`
`[n_pop x n_yrs x n_seas x n_sims]`.
