# Standard normals for one process, drawn once for every replicate

Draws `sim_env[[name]]` as standard normals unless the simulation list
already supplies it, and stops if a supplied one has other dimensions.
The draw functions scale these by the process mean and sd, so process
deviations do not depend on the observation draws before them.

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

  Dimensions, with replicates last.

## Value

`invisible(NULL)`.
