# Rebuild growth for every replicate from its deviations

Runs the fit's
[`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
at each replicate's `ln_growth_devs` and `ln_growth_semipar_devs`, and
writes the result through
[`take_sim_growth_years`](https://chengmatt.github.io/SPoRC/dev/reference/take_sim_growth_years.md).
Under cohort growth, only the years before `growth_cohort_styr` are
built here, and the rest are advanced one year at a time by
[`advance_sim_growth_year`](https://chengmatt.github.io/SPoRC/dev/reference/advance_sim_growth_year.md)
from `growth_state`.

## Usage

``` r
derive_sim_growth(sim_env)
```

## Arguments

- sim_env:

  Simulation environment with `growth_args` from
  [`Setup_Sim_Growth_RE`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Growth_RE.md)
  or `dsem_growth_args` from
  [`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md),
  and the deviation arrays with replicates last.

## Value

`invisible(NULL)`. `sim_env` is modified in place.
