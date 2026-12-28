# Keep a set of tag cohorts in the data

Helper function that cuts everything in the data with a value for each
release cohort to the same cohorts, in whatever order the cohorts are
given.

## Usage

``` r
keep_tag_cohorts(data, keep)
```

## Arguments

- data:

  Data list.

- keep:

  Cohorts to keep.

## Value

Updated `data`.
