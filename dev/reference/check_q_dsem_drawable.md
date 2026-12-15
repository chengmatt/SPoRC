# Stop on a catchability dsem series the operating model cannot draw

A dsem series with its sd fixed at zero has no innovation, so its cells
cannot be drawn from the precision and come back `NaN`. Catchability is
the only process allowed such a series
([`Setup_Mod_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_DSEM.md)
refuses it elsewhere), and conditioning years are read from the fit, so
this stops when the operating model runs past the conditioning years.

## Usage

``` r
check_q_dsem_drawable(sim_list)
```

## Arguments

- sim_list:

  Simulation list, or the environment
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
  built from it.

## Value

`NULL`, invisibly. Called for the error.
