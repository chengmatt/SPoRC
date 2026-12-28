# Keep a set of tag cohorts in a retrospective peel

Helper function that cuts the data
([`keep_tag_cohorts`](https://chengmatt.github.io/SPoRC/dev/reference/keep_tag_cohorts.md)),
and the tag loss parameters and their maps, to the same release cohorts.

## Usage

``` r
keep_tag_cohorts_peel(peel, keep)
```

## Arguments

- peel:

  List with `retro_data`, `retro_parameters` and `retro_mapping`.

- keep:

  Cohorts to keep.

## Value

Updated `peel`.
