# Write years of one replicate's growth into the operating model

Writes weight at age, the size-age transition matrix, and what the
estimation model forms from them in
[`compute_mortality_year`](https://chengmatt.github.io/SPoRC/dev/reference/compute_mortality_year.md),
which are the weight of what each fleet selects, and under selectivity
at length, each fleet's selectivity at age. A fleet that also retains at
length keeps the share
[`get_ret_at_age`](https://chengmatt.github.io/SPoRC/dev/reference/get_ret_at_age.md)
gives, and its discarded fish have their own weight at age, `WAA_disc`.
Weight at age is left as is when it is supplied as data
(`derive_waa = 0`).

## Usage

``` r
take_sim_growth_years(sim_env, sim, growth, yrs)
```

## Arguments

- sim_env:

  Simulation environment with `growth_length_sel` from
  [`Setup_Sim_Growth_RE`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Growth_RE.md)
  or
  [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md).

- sim:

  Replicate index.

- growth:

  Growth list from
  [`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
  or
  [`Get_Growth_Year`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth_Year.md).

- yrs:

  Years to write.

## Value

`invisible(NULL)`. `sim_env` is modified in place.
