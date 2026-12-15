# Compute Francis weights for one composition data source

Helper function used within
[`do_francis_reweighting`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md).
Computes one Francis weight per fleet (and per region and sex where the
composition type splits them) from the standardized residuals of the
mean age or length in each year and season.

## Usage

``` r
get_francis_weights(
  n_regions,
  n_sexes,
  n_fleets,
  n_years,
  n_seas,
  n_bins,
  Use,
  ISS,
  Pred_array,
  Obs_array,
  weights,
  bins,
  comp_type
)
```

## Arguments

- n_regions:

  Number of regions.

- n_sexes:

  Number of sexes.

- n_fleets:

  Number of fleets (fishery or survey).

- n_years:

  Number of years.

- n_seas:

  Number of seasons.

- n_bins:

  Number of age or length bins.

- Use:

  Indicator for whether a composition is used
  `[n_regions x n_years x n_seas x n_fleets]`.

- ISS:

  Input sample sizes
  `[n_regions x n_years x n_seas x n_sexes x n_fleets]`.

- Pred_array:

  Predicted proportions
  `[n_regions x n_years x n_seas x n_bins x n_sexes x n_fleets]`.

- Obs_array:

  Observed proportions, dimensioned the same as `Pred_array`.

- weights:

  Array of weights to fill (usually all `NA`), dimensioned the same as
  `ISS`.

- bins:

  Vector of age or length bins, used to compute the mean age or length.

- comp_type:

  Integer composition type `[n_years x n_fleets]`. Options:

  - `"agg"` (`0`): Aggregated across regions and sexes

  - `"spltRspltS"` (`1`): Split by region and sex

  - `"spltRjntS"` (`2`): Split by region, joint by sex

## Value

List with the filled `weights` and a data frame of the observed and
expected means.
