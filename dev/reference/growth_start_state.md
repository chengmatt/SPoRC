# Growth state at the start of a year

Returns the mean length at the start of each age from the curve (with
the plus group adjusted by
[`plus_group_size`](https://chengmatt.github.io/SPoRC/dev/reference/plus_group_size.md)
when `growth_plus_group = 1`) and the asymptotic length.

## Usage

``` r
growth_start_state(
  growth_pars,
  ages,
  growth_A1,
  growth_A2,
  growth_L0,
  growth_cv_type,
  growth_sd_type,
  growth_plus_group,
  growth_L2_asymptote = 0,
  settle_time = 0
)
```

## Arguments

- growth_pars:

  Growth parameters for the year, natural scale, in the order `L1`,
  `L2`, `K`, `CV1`, `CV2` and `rho` (from
  [`get_growth_pars_year`](https://chengmatt.github.io/SPoRC/dev/reference/get_growth_pars_year.md)).

- ages:

  Model ages.

- growth_A1, growth_A2, growth_L0, growth_cv_type, growth_sd_type,
  growth_plus_group:

  As in
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md).

- growth_L2_asymptote:

  Whether `L2` is the asymptote (default = `0`), see
  [`get_laa_curve`](https://chengmatt.github.io/SPoRC/dev/reference/get_laa_curve.md).

- settle_time:

  Years from the start of the year to when these fish start growing
  (default = `0`). Lengths are read from the curve this much earlier,
  and fish that have not started growing are at age zero on it.

## Value

A list with `L_beg` (mean length at the start of each age) and `Linf`.
