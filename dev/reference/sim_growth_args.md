# Growth arguments the operating model rebuilds growth with

Uses `growth_args` from
[`Setup_Sim_Growth_RE`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Growth_RE.md)
when the fit penalizes its growth deviations, and `dsem_growth_args`
from
[`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)
otherwise. A replicate with its own parameter draw uses its own.

## Usage

``` r
sim_growth_args(sim_env, sim = NULL)
```

## Arguments

- sim_env:

  Simulation environment.

- sim:

  Replicate index, or `NULL` for the arguments all replicates share
  (default = `NULL`).

## Value

Named list of
[`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
arguments, or `NULL`.
