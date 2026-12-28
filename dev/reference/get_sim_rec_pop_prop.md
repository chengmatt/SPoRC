# Proportions of the recruits by population over some years of one replicate

Proportions of the recruits by population over some years of one
replicate

## Usage

``` r
get_sim_rec_pop_prop(sim_env, yrs, sim)
```

## Arguments

- sim_env:

  Simulation environment.

- yrs:

  Year indices.

- sim:

  Replicate index.

## Value

Population proportions `[n_pop x length(yrs)]`, or `NULL` when they are
the same in every year.
