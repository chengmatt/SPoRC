# Start of a season for one tag cohort (mortality and release)

Computes total mortality with the cohort's shedding, the fraction of the
season the cohort is at liberty, the release in its release season, and
survival.

## Usage

``` r
start_tag_cohort_season(
  avail_tc,
  tagged_fish,
  mort,
  ry,
  rseas,
  tr,
  tseas,
  ln_conv_tag_shed_tc,
  conv_tag_t_tagging_tc,
  ln_init_conv_tag_mort_tc,
  seasdur,
  move_timing,
  n_pop,
  n_ages,
  n_sexes
)
```

## Arguments

- avail_tc:

  Tags of the cohort
  `[liberty + 1 x n_seas x n_pop x n_regions x n_ages x n_sexes]`.

- tagged_fish:

  Fish released `[n_pop x n_ages x n_sexes]`, only used in the release
  season.

- mort:

  Output of
  [`get_tag_mort`](https://chengmatt.github.io/SPoRC/dev/reference/get_tag_mort.md)
  for this year and season.

- ry, rseas:

  Years at liberty and season.

- tr, tseas:

  Release region and season.

- ln_conv_tag_shed_tc, conv_tag_t_tagging_tc, ln_init_conv_tag_mort_tc:

  The cohort's tag shedding rate (log scale), fraction of the release
  season remaining at release, and initial tag-induced mortality (log
  scale).

- seasdur:

  Season durations, as fractions of a year.

- move_timing:

  Order of movement and mortality within a season (`0`, `1` or `2`), see
  [`get_tagging_observation_model`](https://chengmatt.github.io/SPoRC/dev/reference/get_tagging_observation_model.md).

- n_pop, n_ages, n_sexes:

  Model dimensions.

## Value

A list with `avail_tc` (the cohort's tags with this season's release
added) and `seas_vals` (`ry`, `tmp_ZAA`, `tmp_ret_FAA`, `tmp_SAA`,
`tag_frac`, `tag_dur`, `tag_moves` and `tag_moves_seas`), which are used
for the rest of the season.
