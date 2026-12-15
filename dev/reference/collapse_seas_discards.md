# Collapse a year's seasonal discards into one annual observation

The discard version of
[`collapse_seas_obs`](https://chengmatt.github.io/SPoRC/dev/reference/collapse_seas_obs.md).
A fleet set to `"aggSeas"` gets one lognormal draw a year, from
[`year_discard_total`](https://chengmatt.github.io/SPoRC/dev/reference/year_discard_total.md),
written into the season the fit keeps it in.

## Usage

``` r
collapse_seas_discards(sim_env, y, sim, bias_correct_oe = 0)
```

## Arguments

- sim_env:

  Simulation environment, after the year's seasonal discards are drawn.

- y, sim:

  Year and replicate indices.

- bias_correct_oe:

  Whether lognormal draws are at their mean (default = `0`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
