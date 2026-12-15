# Get the default release platform for tag cohorts

Helper function that releases every tag cohort from the survey, fleet 1.
The estimation and operating models only read the platform when
`conv_fish_tag_attr` leaves a dimension of the released fish to be
spread by selectivity.

## Usage

``` r
default_tag_release_platform(conv_tag_release_indicator)
```

## Arguments

- conv_tag_release_indicator:

  Release cohorts, one row each.

## Value

Character matrix `[n_cohorts x 2]` of platform and fleet, or `NULL` when
there are no cohorts.
