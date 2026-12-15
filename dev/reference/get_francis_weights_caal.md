# Compute Francis weights for conditional age-at-length compositions

Helper function used within
[`do_francis_reweighting`](https://chengmatt.github.io/SPoRC/dev/reference/do_francis_reweighting.md).
The mean ages of the length bins aged in a year and season are combined
(weighted by the number aged in each bin) into one standardized
residual, following Francis (2011, TA1.8). This gives one weight per
fleet, and per region and sex where the composition type splits them.

## Usage

``` r
get_francis_weights_caal(
  n_regions,
  n_sexes,
  n_fleets,
  n_years,
  n_seas,
  n_lens,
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

- n_lens:

  Number of length bins.

- Use:

  Indicator for whether a composition is used
  `[n_regions x n_years x n_seas x n_lens x n_fleets]`.

- ISS:

  Input sample sizes
  `[n_regions x n_years x n_seas x n_lens x n_sexes x n_fleets]`.

- Pred_array:

  Predicted proportions
  `[n_regions x n_years x n_seas x n_lens x n_ages x n_sexes x n_fleets]`.

- Obs_array:

  Observed proportions, dimensioned the same as `Pred_array`.

- weights:

  Array of weights to fill, dimensioned the same as `ISS`.

- bins:

  Vector of age bins, used to compute the mean age.

- comp_type:

  Integer composition type `[n_years x n_fleets]`, with the same options
  as in
  [`get_francis_weights`](https://chengmatt.github.io/SPoRC/dev/reference/get_francis_weights.md).

## Value

List with the filled `weights` and a data frame of the observed and
expected mean ages for each length bin.
