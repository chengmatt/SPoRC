# Seasons the fit holds its year totals in

For each data source reported once a year, gets the season flagged in
the fit's `Use` array in each year, which is where the operating model
draws that year's total (`seas_agg_slot` in
[`Setup_Sim_Fishing`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md)
and
[`Setup_Sim_Survey`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md)).
Years with no observation use season 1, and years past the fit repeat
the last fitted year.

## Usage

``` r
seas_agg_slot_list(data, n_yrs, platform)
```

## Arguments

- data:

  Data list from the fitted model.

- n_yrs:

  Number of years in the operating model.

- platform:

  `"fish"` or `"srv"`.

## Value

Named list of integer matrices `[n_yrs x n_fleets]`, one per data source
with a fleet reported once a year.
