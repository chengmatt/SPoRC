# Selectivity at length for the rebuilt size-age transition matrices

Gets the reported selectivity at length, extended to the operating
model's years, and which fleets weight their catch by what they select.

## Usage

``` r
sim_growth_length_sel(data, rep, n_sim_yrs)
```

## Arguments

- data:

  Data list from the fitted model.

- rep:

  Report list from the fitted model, only needed under selectivity at
  length.

- n_sim_yrs:

  Number of years in the operating model.

## Value

List with the three selectivity type indicators, the selected weight
indicators, the ages the fishery and survey do not select (`NULL` for
none) and the fishery, retention and survey selectivity at length.
