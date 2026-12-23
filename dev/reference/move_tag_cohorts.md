# Movement of every tag cohort at liberty in a season

Moves each cohort at liberty with the season's movement matrix (or its
seasonal operator under `move_timing = 2`). Under `move_timing = 0`,
tags are moved first and mortality follows in
[`end_tag_cohort_season`](https://chengmatt.github.io/SPoRC/dev/reference/end_tag_cohort_season.md).
Under `move_timing = 1`, each cohort is survived and then moved. Under
`move_timing = 2`, cohorts in the same shedding group with the same time
at liberty share one seasonal operator.

## Usage

``` r
move_tag_cohorts(
  tag_avail_cohort,
  cohort_seas_vals,
  cohorts_at_liberty,
  rseas,
  move_seas,
  rate_seas,
  tag_shed_group,
  move_timing,
  do_recruits_move,
  expm_nsub,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  len_seas = 1
)
```

## Arguments

- tag_avail_cohort:

  List of each cohort's tags.

- cohort_seas_vals:

  List of each cohort's `seas_vals`, from
  [`start_tag_cohort_season`](https://chengmatt.github.io/SPoRC/dev/reference/start_tag_cohort_season.md).

- cohorts_at_liberty:

  Cohorts at liberty this season.

- rseas:

  Season index.

- move_seas:

  Movement matrices of the season
  `[n_pop x region from x region to x n_ages x n_sexes]`.

- rate_seas:

  Movement rates of the season's steps
  `[n_pop x region from x region to x n_steps x n_ages x n_sexes]`,
  under `move_timing = 2` (otherwise `NULL`); a season not split into
  steps is one step.

- tag_shed_group:

  Shedding group of each cohort, from
  [`get_tag_shed_group`](https://chengmatt.github.io/SPoRC/dev/reference/get_tag_shed_group.md).

- move_timing, do_recruits_move, expm_nsub:

  Movement settings.

- n_pop, n_regions, n_ages, n_sexes:

  Model dimensions.

- len_seas:

  Each of the season's steps' share of it (default = `1`, the season is
  one step). Cohorts released partway through the season take the steps
  after their release.

## Value

A list with `tag_avail_cohort` (moved under `move_timing = 0`), and
`tag_step_cohort` and `tag_int_cohort` (each cohort's tags at the end of
the season and integrated over the season, under `move_timing` of `1` or
`2`).
