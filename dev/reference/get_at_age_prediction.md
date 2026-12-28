# Predicted value for one at-age observation

Catch and discards are already at age and only need their units applied.
Since the discards are dead discards, they are divided by the discard
mortality rate to give the total discards the observation counts, as for
the aggregated discards. The survey index applies an age-specific
catchability to the numbers available to that fleet. Population, region
and sex are given as index vectors. A dimension the fleet splits is a
single index, and a dimension it sums over is the whole range.

## Usage

``` r
get_at_age_prediction(source, arrays, p_idx, r_idx, s_idx, y, seas, a, f)
```

## Arguments

- source:

  Data source: `"catch"`, `"discard"` or `"srv_index"`.

- arrays:

  Named list of the model arrays used: `CAA`, `DAA`, `SrvIAA`,
  `WAA_fish`, `WAA_disc` (weight at age of the discarded fish,
  `WAA_fish` when it is not given), `dmr`, `catch_units` and
  `discard_units`. The index arrays already include the fleet's
  selectivity, timing and movement. A fleet fit age by age uses the
  `"nonparfree"` selectivity form, so its selectivity gives both the
  shape and height of catchability at age.

- p_idx, r_idx, s_idx:

  Population, region and sex indices, each either one index or the whole
  range of that dimension.

- y, seas, a, f:

  Year, season, model age and fleet indices. `seas` is one season, or
  every season of the year for a data source reported as a year total.

## Value

The predicted observation (a single value).
