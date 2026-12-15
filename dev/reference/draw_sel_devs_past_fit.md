# Draw one replicate's selectivity deviations past the fit

Draws the deviations on from the replicate's fitted ones under the
fitted process and rebuilds selectivity with
[`Get_Selex_Array`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md)
over the fitted and projection years, with the projection years using
the terminal year's blocks and model. Each region, sex and fleet's
projection years are then scaled so the terminal fitted year matches the
fit.

## Usage

``` r
draw_sel_devs_past_fit(sim_env, type, data, pars, args, selex, n_proj_om, sim)
```

## Arguments

- sim_env:

  Simulation environment.

- type:

  `"fish"`, `"ret"` or `"srv"`.

- data:

  Data list from the fitted model.

- pars:

  This replicate's parameter list.

- args:

  The
  [`Get_Selex_Array`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Selex_Array.md)
  arguments the fitted years were rebuilt with, with the replicate's
  deviations.

- selex:

  Selectivity from that rebuild.

- n_proj_om:

  Number of years the operating model runs past the fit.

- sim:

  Replicate index.

## Value

`invisible(NULL)`. `sim_env` is modified in place.
