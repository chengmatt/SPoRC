# Tag shedding groups

Cohorts mapped to the same estimated shedding parameter, or fixed at the
same shedding value, are in one group, numbered by the first cohort in
the group. Under `move_timing = 2`, the cohorts in a group share one
seasonal movement operator.

## Usage

``` r
get_tag_shed_group(conv_tag_shed_map, ln_conv_tag_shed)
```

## Arguments

- conv_tag_shed_map:

  Map of `ln_conv_tag_shed` for each cohort (`NA` where fixed), or
  `NULL`, which puts every cohort in its own group.

- ln_conv_tag_shed:

  Tag shedding rate of each cohort, log scale.

## Value

Group number of each cohort.
