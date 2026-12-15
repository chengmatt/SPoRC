# One replicate's growth deviations

One replicate's growth deviations

## Usage

``` r
sim_growth_devs(sim_env, par_name, sim)
```

## Arguments

- sim_env:

  Simulation environment.

- par_name:

  `"ln_growth_devs"` or `"ln_growth_semipar_devs"`.

- sim:

  Replicate index.

## Value

The five-dimensional array
[`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
takes, or `NULL` when the operating model has no such array.
