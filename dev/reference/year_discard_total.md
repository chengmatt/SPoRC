# A fleet's discards for the year in one region

Total discards, or the discarded fraction of the total catch, summed
over seasons and populations before any fraction is taken, as
[`get_discard_pred`](https://chengmatt.github.io/SPoRC/dev/reference/get_discard_pred.md)
in the estimation model.

## Usage

``` r
year_discard_total(sim_env, r, y, f, sim, pops)
```

## Arguments

- sim_env:

  Simulation environment, after the year's dynamics.

- r, y, f, sim:

  Region, year, fleet and replicate indices.

- pops:

  Populations to sum, either all of them for the regional data source,
  one for the population-specific one.

## Value

Discards in the fleet's `discard_units`.
