# Redraw the compositions a fleet reports once a year

A composition set to `"aggSeas"` is one draw a year from the expected
numbers summed over seasons, as in the estimation model. The draw goes
in the season from
[`seas_agg_season`](https://chengmatt.github.io/SPoRC/dev/reference/seas_agg_season.md),
at that season's sample size, and the fleet's seasonal draws are
cleared.

## Usage

``` r
redraw_year_total_comps(sim_env, platform, y, sim)
```

## Arguments

- sim_env:

  Simulation environment, after the year's seasonal draws.

- platform:

  `"fish"` or `"srv"`.

- y, sim:

  Year and replicate indices.

## Value

`invisible(NULL)`. `sim_env` is modified in place.
