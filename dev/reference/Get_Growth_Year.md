# Cohort growth, one year at a time

Used with
[`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
under cohort growth (`growth_tv_type = 1`). For year `y`, builds every
key, length and weight from the start-of-year lengths, then advances the
lengths to the next year with that year's parameters. Propagated ages
grow by the year's increment, the first propagated age is placed on the
year's curve, ages in the linear phase keep the length at `A1` their
cohort was born with, and the plus group length is the average of the
cohort entering it and the fish already in it, weighted by their numbers
at the start of the year. The CV at age is kept at the first year's
values.

## Usage

``` r
Get_Growth_Year(
  growth,
  y,
  NAA_y,
  ln_growth_pars,
  ln_growth_devs,
  growth_tv_model,
  growth_tv_link,
  growth_par_bounds,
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
  n_seas,
  n_sexes,
  t_srv,
  ln_growth_semipar_devs = NULL,
  growth_semipar = 0,
  growth_settle_time = NULL
)
```

## Arguments

- growth:

  Output of
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md),
  with the years before cohort growth starts filled.

- y:

  Year index.

- NAA_y:

  Numbers at age at the start of year `y`
  `[n_pop x n_regions x n_ages x n_sexes]`, used for the plus group.

- ln_growth_pars, ln_growth_devs, growth_tv_model, growth_tv_link,
  growth_par_bounds:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- growth_A1, growth_A2, growth_L0, growth_len_lower, growth_cv_type,
  growth_sd_type, growth_dist, growth_plus_group:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- growth_L2_asymptote:

  Whether `L2` is the asymptote (default = `0`), see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- derive_waa, wt_len_pars, ages, seasdur, spawn_seas, t_spawn, n_pop,
  n_regions, n_seas, n_sexes:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- t_srv:

  Survey timing, as in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- ln_growth_semipar_devs:

  Deviations on mean length at age, as in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
  (default = `NULL`, none).

- growth_semipar:

  Process error structure of those deviations, as in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
  (default = `0`, none).

- growth_settle_time:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
  (default = `NULL`, all zero).

## Value

The `growth` list with year `y` filled and, when a year follows,
`L_beg[,, y + 1,,]` set to the start-of-year lengths of the next year.
