# Mean length and spread of every age at one point in a year

Returns the mean length and standard deviation of each age at elapsed
time `e` into the year. Under curve growth (`cohort = 0`), each age is
read from the year's curve, with the plus group grown from its adjusted
size. Under cohort growth, propagated ages grow from the start-of-year
lengths `L_beg` by the year's increment, ages still in the linear phase
use the length at `A1` their cohort was born with, and ages past `A1`
that are not yet propagated are on the current year's curve.

## Usage

``` r
growth_laa_at(
  e,
  growth_pars,
  ages,
  growth_A1,
  growth_A2,
  growth_L0,
  growth_cv_type,
  growth_sd_type,
  cohort,
  L_beg,
  L1_birth,
  cv_ref,
  a_prop,
  len_devs = NULL,
  growth_L2_asymptote = 0,
  settle_time = 0
)
```

## Arguments

- e:

  Elapsed time into the year, in years.

- growth_pars:

  Growth parameters for the year, natural scale, as in
  [`growth_start_state`](https://chengmatt.github.io/SPoRC/dev/reference/growth_start_state.md).

- ages:

  Model ages.

- growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- cohort:

  Whether lengths are advanced by cohort (`1`) or read from the year's
  curve (`0`).

- L_beg:

  Mean length at the start of the year for each age.

- L1_birth:

  Mean length at `A1` in the birth year of each age's cohort, used under
  cohort growth.

- cv_ref:

  CV at each age used in place of the CV from the curve, or `NULL`.

- a_prop:

  First age that is propagated under cohort growth (the first integer
  age past `A1`).

- len_devs:

  Deviations on mean length at age, log scale, one per age (default =
  `NULL`, parametric curve only).

- growth_L2_asymptote:

  Whether `L2` is the asymptote (default = `0`), see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- settle_time:

  As in
  [`growth_start_state`](https://chengmatt.github.io/SPoRC/dev/reference/growth_start_state.md)
  (default = `0`).

## Value

A list with `L`, `sd`, `cv` and `Linf`.
