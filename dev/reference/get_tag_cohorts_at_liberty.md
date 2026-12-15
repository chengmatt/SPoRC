# Tag cohorts at liberty in a year and season

Returns the cohorts released at or before this season that are still
within their years at liberty.

## Usage

``` r
get_tag_cohorts_at_liberty(
  y,
  rseas,
  conv_tag_release_indicator,
  conv_tag_max_liberty
)
```

## Arguments

- y, rseas:

  Year and season indices.

- conv_tag_release_indicator:

  Release region, year and season of each cohort
  `[n_conv_tag_cohorts x 3]`.

- conv_tag_max_liberty:

  Maximum number of years a cohort is followed.

## Value

Cohort indices.
