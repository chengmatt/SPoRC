# End of a season for one tag cohort (ageing and recaptures)

Applies survival (after movement under `move_timing = 0`), moves tags to
the next season or the next year and age, applies the state-space
numbers at age scalar, and predicts recaptures. A season where the
cohort is not at liberty (`conv_tag_t_tagging = 0` at release) has no
recaptures.

## Usage

``` r
end_tag_cohort_season(
  avail_tc,
  recap_tc,
  seas_vals,
  tag_step,
  tag_int,
  y,
  rseas,
  n_seas,
  reporting_y,
  NAA_scalar,
  move_timing,
  n_pop,
  n_regions,
  n_ages,
  n_sexes,
  n_fish_fleets
)
```

## Arguments

- avail_tc, recap_tc:

  Tags of the cohort
  `[liberty + 1 x n_seas x n_pop x n_regions x n_ages x n_sexes]` and
  predicted recaptures
  `[liberty x n_seas x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets]`.

- seas_vals:

  The cohort's `seas_vals`, from
  [`start_tag_cohort_season`](https://chengmatt.github.io/SPoRC/dev/reference/start_tag_cohort_season.md).

- tag_step, tag_int:

  The cohort's tags at the end of the season and integrated over the
  season, from
  [`move_tag_cohorts`](https://chengmatt.github.io/SPoRC/dev/reference/move_tag_cohorts.md)
  (`NULL` under `move_timing = 0`).

- y, rseas, n_seas:

  Year index, season index and number of seasons.

- reporting_y:

  Tag reporting rates in year `y` `[n_regions x n_fish_fleets]`.

- NAA_scalar:

  State-space numbers at age scalar
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, or `NULL`.

- move_timing:

  Order of movement and mortality within a season (`0`, `1` or `2`), see
  [`get_tagging_observation_model`](https://chengmatt.github.io/SPoRC/dev/reference/get_tagging_observation_model.md).

- n_pop, n_regions, n_ages, n_sexes, n_fish_fleets:

  Model dimensions.

## Value

A list with `avail_tc` and `recap_tc`.
