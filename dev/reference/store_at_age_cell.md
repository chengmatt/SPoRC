# Write a simulated at-age cell into its true and observed containers

Write a simulated at-age cell into its true and observed containers

## Usage

``` r
store_at_age_cell(sim_env, data_source, drawn, r, y, seas, f, sim, p = NULL)
```

## Arguments

- sim_env:

  Simulation environment.

- data_source:

  Data source, such as `"CatchAA"`.

- drawn:

  List from
  [`sim_at_age_cell`](https://chengmatt.github.io/SPoRC/dev/reference/sim_at_age_cell.md).

- r, y, seas, f, sim:

  Region, year, season, fleet and replicate indices.

- p:

  Population index, for a population-specific data source (default =
  `NULL`, the aggregated one).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
