# Make the simulated data near perfect

Sets every observation sd to `obs_sd` and every nonzero input sample
size to `iss`, including the population-specific and at-age data sources
and the estimated part of an index sd. Process error is left as is. A
multivariate normal index keeps its correlations at a marginal sd of
`obs_sd`, and tag recaptures keep their error.

## Usage

``` r
make_data_perfect(sim_list, obs_sd = 0.001, iss = 1e+06)
```

## Arguments

- sim_list:

  Simulation list after the `Setup_Sim_*` functions.

- obs_sd:

  Observation sd to use (default = `1e-3`).

- iss:

  Input sample size to use for every composition (default = `1e6`).

## Value

`sim_list` with its observation error replaced.
