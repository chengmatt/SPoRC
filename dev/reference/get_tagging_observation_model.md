# Tagging observation model

Follows each conventional tag cohort through release, movement,
mortality and ageing, and predicts recaptures in every recapture year
and season. Called from the objective when any fleet has tagging data,
after selectivity, movement, mortality and numbers at age have been
computed. Cohorts are followed by calendar year, so cohorts at liberty
in a season share that season's movement matrix.

## Usage

``` r
get_tagging_observation_model(
  n_fish_fleets,
  n_regions,
  n_conv_tag_cohorts,
  n_yrs,
  n_seas,
  n_pop,
  n_ages,
  n_sexes,
  conv_tag_fish_reporting_blocks,
  conv_tag_fish_reporting_pars,
  conv_tag_fish_reporting,
  conv_tag_release_indicator,
  conv_tag_max_liberty,
  use_conv_fish_tagging,
  Fmort,
  fish_sel,
  ret_sel,
  dmr,
  natmort,
  seasdur,
  ln_conv_tag_shed,
  conv_tag_t_tagging,
  conv_tagged_fish,
  conv_fish_tag_attr,
  conv_tag_release_platform,
  srv_sel,
  NAA_bef,
  ln_init_conv_tag_mort,
  do_recruits_move,
  Movement,
  conv_tag_fish_avail,
  pred_conv_tag_fish_recap,
  Mrate = NULL,
  move_steps = NULL,
  move_timing = 0,
  expm_nsub = 0,
  NAA_scalar = NULL,
  conv_tag_shed_map = NULL
)
```

## Arguments

- n_fish_fleets, n_regions, n_conv_tag_cohorts, n_yrs, n_seas, n_pop,
  n_ages, n_sexes:

  Model dimensions.

- conv_tag_fish_reporting_blocks:

  Reporting rate block of each year
  `[n_regions x n_yrs x n_fish_fleets]`.

- conv_tag_fish_reporting_pars:

  Tag reporting rates `[n_regions x n_blocks x n_fish_fleets]`, logit
  scale.

- conv_tag_fish_reporting:

  Empty array for the reporting rates
  `[n_regions x n_yrs x n_fish_fleets]`, returned filled on the natural
  scale.

- conv_tag_release_indicator:

  Release region, year and season of each cohort
  `[n_conv_tag_cohorts x 3]`.

- conv_tag_max_liberty:

  Maximum number of years a cohort is followed.

- use_conv_fish_tagging:

  Whether each fishery fleet has tagging data (`0` or `1`), of length
  `n_fish_fleets`.

- Fmort:

  Fishing mortality `[n_regions x n_yrs x n_seas x n_fish_fleets]`.

- fish_sel:

  Fishery selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets]`.

- ret_sel:

  Retention, the same dimensions as `fish_sel`.

- dmr:

  Discard mortality rate `[n_regions x n_yrs x n_seas x n_fish_fleets]`.

- natmort:

  Natural mortality at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`.

- seasdur:

  Season durations, as fractions of a year.

- ln_conv_tag_shed:

  Tag shedding rate of each cohort, log scale.

- conv_tag_t_tagging:

  Fraction of the release season remaining at release for each cohort
  (`1` is released at the start of the season).

- conv_tagged_fish:

  Tag releases of each cohort, passed to
  [`release_conv_tag_attr`](https://chengmatt.github.io/SPoRC/dev/reference/release_conv_tag_attr.md).

- conv_fish_tag_attr:

  Which dimensions are recorded at release for each cohort, see
  [`release_conv_tag_attr`](https://chengmatt.github.io/SPoRC/dev/reference/release_conv_tag_attr.md).

- conv_tag_release_platform:

  Release platform of each cohort, see
  [`release_conv_tag_attr`](https://chengmatt.github.io/SPoRC/dev/reference/release_conv_tag_attr.md).

- srv_sel:

  Survey selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets]`,
  used when releases are apportioned by a survey.

- NAA_bef:

  Numbers at age before movement
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`, used to
  apportion releases.

- ln_init_conv_tag_mort:

  Initial tag-induced mortality of each cohort, log scale.

- do_recruits_move:

  Whether recruits move (`0` or `1`).

- Movement:

  Movement matrices
  `[n_pop x region from x region to x n_yrs x n_seas x n_ages x n_sexes]`.

- conv_tag_fish_avail:

  Empty array for tags available for recapture
  `[liberty + 1 x n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes]`.

- pred_conv_tag_fish_recap:

  Empty array for predicted recaptures
  `[liberty x n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets]`.

- Mrate:

  Instantaneous movement rates, the same dimensions as `Movement`
  (default = `NULL`). Only used when `move_timing = 2`.

- move_steps:

  The steps, with each one's season (`seas`), share of its season
  (`len`) and rates (`Mrate`, laid out as `Mrate` with the steps in
  place of the seasons) (default = `NULL`, each season one step at
  `Mrate`).

- move_timing:

  Order of movement and mortality within a season (default = `0`).
  Options:

  - `0`: Movement, then mortality

  - `1`: Mortality, then movement

  - `2`: Both together, through the matrix exponential

- expm_nsub:

  How the matrix exponential is evaluated under `move_timing = 2`, see
  [`mat_exp`](https://chengmatt.github.io/SPoRC/dev/reference/mat_exp.md)
  (default = `0`, exact).

- NAA_scalar:

  Scalar the state-space numbers at age applied to the deterministic
  prediction `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`,
  one where it did not apply (default = `NULL`). Tagged fish are part of
  the population, so every cohort takes the same scalar. `NULL` keeps
  tags on the deterministic trajectory, which is only correct when the
  state is turned off.

- conv_tag_shed_map:

  Map of `ln_conv_tag_shed` for each cohort (`NA` where fixed), see
  [`get_tag_shed_group`](https://chengmatt.github.io/SPoRC/dev/reference/get_tag_shed_group.md)
  (default = `NULL`, every cohort in its own group).

## Value

A list with `conv_tag_fish_reporting`, `conv_tag_fish_avail` and
`pred_conv_tag_fish_recap`.
