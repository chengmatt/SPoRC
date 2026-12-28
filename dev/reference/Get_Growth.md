# Growth module

Builds the size-age transition (age-length key) arrays and, when
`derive_waa = 1`, weight at age from the growth parameters, for every
year. Each fleet has its own key and weight at age, evaluated at that
fleet's timing in the season, with fishery fleets at mid season, surveys
at `t_srv`, and spawning at `t_spawn`.

## Usage

``` r
Get_Growth(
  ln_growth_pars,
  growth_A1,
  growth_A2,
  growth_L0,
  growth_len_lower,
  growth_cv_type,
  growth_sd_type,
  growth_dist,
  growth_plus_group,
  growth_L2_asymptote = 0,
  derive_waa,
  wt_len_pars,
  ages,
  seasdur,
  spawn_seas,
  t_spawn,
  n_pop,
  n_regions,
  n_yrs,
  n_seas,
  n_sexes,
  n_fish_fleets,
  n_srv_fleets,
  t_srv,
  ln_growth_devs = NULL,
  growth_tv_model = NULL,
  growth_tv_link = 0,
  growth_par_bounds = NULL,
  growth_tv_type = 0,
  growth_cohort_styr = 1,
  years_eval = NULL,
  ln_growth_semipar_devs = NULL,
  growth_semipar = 0,
  growth_settle_time = NULL
)
```

## Arguments

- ln_growth_pars:

  Growth parameters `[n_pop x n_regions x n_sexes x n_growth_pars]`, log
  scale, in the order `L1`, `L2`, `K`, `CV1`, `CV2` and, for the
  Richards form, `rho`.

- growth_A1:

  Reference age for `L1`, see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- growth_A2:

  Reference age for `L2`, see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- growth_L0:

  Length at age zero.

- growth_len_lower:

  Lower edges of the length bins.

- growth_cv_type:

  How the CV is interpolated, see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- growth_sd_type:

  Whether the CV parameters are CVs or standard deviations, see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- growth_dist:

  Distribution of length at age, see
  [`get_alk`](https://chengmatt.github.io/SPoRC/dev/reference/get_alk.md).

- growth_plus_group:

  Whether to adjust the plus group length with
  [`plus_group_size`](https://chengmatt.github.io/SPoRC/dev/reference/plus_group_size.md)
  (`0` or `1`).

- growth_L2_asymptote:

  Whether `L2` is the asymptote (default = `0`), see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- derive_waa:

  Whether to build weight at age from the key (`0` or `1`).

- wt_len_pars:

  Weight-length parameters \\a\\ and \\b\\ in \\W = a L^b\\
  `[n_pop x n_regions x n_sexes x 2]`. Only used when `derive_waa = 1`.

- ages:

  Model ages.

- seasdur:

  Season durations, as fractions of a year.

- spawn_seas:

  Spawning season.

- t_spawn:

  Fraction of the spawning season elapsed at spawning.

- n_pop, n_regions, n_yrs, n_seas, n_sexes, n_fish_fleets, n_srv_fleets:

  Model dimensions.

- t_srv:

  Survey timing `[n_regions x n_seas x n_srv_fleets]`, the fraction of
  the season elapsed when each survey is taken.

- ln_growth_devs:

  Time-varying deviations
  `[n_pop x n_regions x n_yrs x n_growth_pars x n_sexes]` (default =
  `NULL`, none). Years past `n_yrs` are not used, e.g., the projected
  years under cohort growth.

- growth_tv_model:

  Time variation of each parameter, see
  [`get_growth_pars_year`](https://chengmatt.github.io/SPoRC/dev/reference/get_growth_pars_year.md)
  (default = `NULL`, all constant).

- growth_tv_link:

  Link for the deviations (default = `0`). `0` is the log link and `1`
  is the logit link within `growth_par_bounds`.

- growth_par_bounds:

  Bounds `[n_growth_pars x 2]` for the logit link (default = `NULL`).

- growth_tv_type:

  How time-varying growth is applied (default = `0`). `0` ("curve") puts
  each year on its own curve, while `1` ("cohort") advances lengths by
  cohort.

- growth_cohort_styr:

  Year index where cohort growth starts (default = `1`).

- years_eval:

  Years to evaluate (default = `NULL`, every year, or the years up to
  `growth_cohort_styr` under cohort growth).

- ln_growth_semipar_devs:

  Deviations on mean length at age
  `[n_pop x n_regions x n_yrs x n_ages x n_sexes]`, log scale (default =
  `NULL`, none). These multiply the parametric mean length at age, while
  the CV at age is unchanged.

- growth_semipar:

  Process error structure of those deviations (default = `0`, none).
  Only whether it is nonzero is used here, since the penalty is in the
  objective.

- growth_settle_time:

  Years from the start of the year to when each population starts
  growing `[n_pop]` (default = `NULL`, all zero).

## Value

A list with:

- `SizeAgeTrans_fish`, `SizeAgeTrans_srv`:

  Age-length key of each fleet
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_fleets]`

- `SizeAgeTrans_spawn`:

  Age-length key at spawning
  `[n_pop x n_regions x n_yrs x n_lens x n_ages x n_sexes]`

- `mean_LAA_fish`, `sd_LAA_fish`, `mean_LAA_srv`, `sd_LAA_srv`:

  Mean and standard deviation of length at age of each fleet
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]`

- `mean_LAA_spawn`, `sd_LAA_spawn`:

  Mean and standard deviation of length at age at spawning
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes]`

- `L_beg`:

  Mean length at the start of the year
  `[n_pop x n_regions x n_yrs x n_ages x n_sexes]`

- `Linf`:

  Asymptotic length `[n_pop x n_regions x n_yrs x n_sexes]`

- `growth_pars_y`:

  Growth parameters in each year
  `[n_pop x n_regions x n_yrs x 6 x n_sexes]`

- `WAA`, `WAA_fish`, `WAA_srv`:

  Weight at age at spawning, and of each fishery and survey fleet (only
  when `derive_waa = 1`)

## Time variation

With no deviations, the key is built once and used for all years. With
deviations and `growth_tv_type = 0` ("curve"), each year's lengths are
read from that year's curve. Under `growth_tv_type = 1` ("cohort"),
lengths are advanced cohort by cohort from `growth_cohort_styr`, which
needs each year's numbers at age for the plus group. Those years are
filled one at a time within the population dynamics by
[`Get_Growth_Year`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth_Year.md),
so only the years up to `growth_cohort_styr` are evaluated here (all on
the first year's curve).

## Timing within the year

Each point in a season is the season's start (the summed durations of
earlier seasons) plus the elapsed fraction of the season times its
duration. Mean length is read from the curve at the integer age plus
that elapsed time, and the plus group grows from its adjusted size over
the same elapsed time. Thus, under constant growth, splitting the year
into seasons does not change mean length. Fleets with the same timing
share one evaluation. Seasonal multipliers on \\K\\ are not used.
