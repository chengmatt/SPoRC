# Check the dimensions of an estimation model input

Checks that `x` has the dimensions expected for the input named in
`what` (biological inputs, movement, fishery and survey observations, or
tagging data), and stops with an error if it does not. The dimension
arguments default to `NULL`, and only those used by `what` are needed.
Dimensions that depend on the observed data, such as observed ages or
length bins, are not always checked.

## Usage

``` r
check_data_dimensions(
  x,
  n_pop = NULL,
  n_regions = NULL,
  n_years = NULL,
  n_ages = NULL,
  n_seas = NULL,
  n_lens = NULL,
  n_sexes = NULL,
  n_fish_fleets = NULL,
  n_srv_fleets = NULL,
  conv_tag_max_liberty = NULL,
  n_conv_tag_cohorts = NULL,
  what
)
```

## Arguments

- x:

  Array or vector to check.

- n_pop:

  Number of populations.

- n_regions:

  Number of regions.

- n_years:

  Number of model years.

- n_ages:

  Number of ages.

- n_seas:

  Number of seasons.

- n_lens:

  Number of length bins.

- n_sexes:

  Number of sexes.

- n_fish_fleets:

  Number of fishery fleets.

- n_srv_fleets:

  Number of survey fleets.

- conv_tag_max_liberty:

  Maximum number of seasons at liberty for conventional tags.

- n_conv_tag_cohorts:

  Number of conventional tag cohorts.

- what:

  Name of the input being checked, which sets the expected dimensions.

## Value

No return value. Called for its error.
