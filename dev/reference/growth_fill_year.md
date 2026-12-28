# Fill the growth output of one population, region and sex for a set of years

Evaluates growth at every point in the season a fleet or spawning needs,
builds the age-length keys and weight at age, and writes them into the
years in `fill_yrs`, which all start from the same state.

## Usage

``` r
growth_fill_year(
  out,
  p,
  r,
  s,
  fill_yrs,
  growth_pars,
  L_beg,
  L1_birth,
  cv_ref_fn,
  a_prop,
  cohort,
  ages,
  growth_A1,
  growth_A2,
  growth_L0,
  growth_len_lower,
  growth_cv_type,
  growth_sd_type,
  growth_dist,
  derive_waa,
  w_mid,
  seasdur,
  spawn_seas,
  t_spawn,
  n_seas,
  t_srv,
  len_devs = NULL,
  growth_L2_asymptote = 0,
  settle_time = 0
)
```

## Arguments

- out:

  Growth output list, from
  [`growth_containers`](https://chengmatt.github.io/SPoRC/dev/reference/growth_containers.md).

- p, r, s:

  Population, region and sex indices.

- fill_yrs:

  Years to fill.

- growth_pars:

  Growth parameters for these years, natural scale, as in
  [`growth_start_state`](https://chengmatt.github.io/SPoRC/dev/reference/growth_start_state.md).

- L_beg:

  Mean length at the start of the year for each age.

- L1_birth:

  Mean length at `A1` in the birth year of each age's cohort, used under
  cohort growth (`NULL` otherwise).

- cv_ref_fn:

  Function of elapsed time that returns the CV at age from the first
  year's curve, used under cohort growth (`NULL` otherwise).

- a_prop:

  First age that is propagated under cohort growth (`NULL` otherwise).

- cohort:

  Whether lengths are advanced by cohort (`1`) or read from the year's
  curve (`0`).

- ages:

  Model ages.

- growth_A1, growth_A2, growth_L0, growth_len_lower, growth_cv_type,
  growth_sd_type, growth_dist:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- derive_waa:

  Whether to build weight at age (`0` or `1`).

- w_mid:

  Weight at the length bin midpoints.

- seasdur, spawn_seas, t_spawn, n_seas, t_srv:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- len_devs:

  Deviations on mean length at age, log scale, one per age (default =
  `NULL`, none).

- growth_L2_asymptote:

  Whether `L2` is the asymptote (default = `0`), see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

## Value

`out` with these years filled.
