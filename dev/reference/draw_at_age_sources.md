# Draw one fleet's at-age data sources for a region, year and season

Draws the aggregated data source, then the population-specific one, from
[`at_age_quantity`](https://chengmatt.github.io/SPoRC/dev/reference/at_age_quantity.md).
A fleet whose observation is a year total (`_seas_Type`) is drawn in the
last season from every season summed, into the season its use indicators
name.

## Usage

``` r
draw_at_age_sources(sim_env, source, y, seas, r, f, sim, bias_correct_oe = 0)
```

## Arguments

- sim_env:

  Simulation environment.

- source:

  `"catch"`, `"discard"` or `"srv_idx"`.

- y, seas, r, f, sim:

  Year, season, region, fleet and replicate indices.

- bias_correct_oe:

  Whether lognormal draws are at their mean (default = `0`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
