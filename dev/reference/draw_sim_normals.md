# Standard normals for one process, drawn once for every replicate

Draws `sim_env[[name]]` as independent standard normals of size `dims`
unless the simulation list already gave it, and stops on one given at
another size. The draw functions scale these by the process's mean and
sd, so the deviations do not depend on what the observations drew before
them.

## Usage

``` r
draw_sim_normals(sim_env, name, dims)
```

## Arguments

- sim_env:

  Simulation environment, modified in place.

- name:

  Name the normals are stored under.

- dims:

  Dimensions, replicate last.

## Value

`invisible(NULL)`.
