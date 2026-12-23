# Set up growth deviations for the operating model

Sets up what each replicate needs to rebuild growth from its own
deviations, including the fit's time-varying and semi-parametric growth
settings, deviation maps, process error parameters,
[`Get_Growth`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Growth.md)
arguments and, under selectivity at length, the reported selectivity at
length. When the fit penalizes its own growth deviations,
[`draw_sim_growth_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_growth_devs.md)
keeps the fit's values over `n_cond_yrs` and draws the years after them
in
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md).
Nothing is set up when a dsem holds or links a growth deviation
([`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)
does this instead), when growth is supplied as data, or when growth has
no deviations.

## Usage

``` r
Setup_Sim_Growth_RE(
  sim_list,
  data,
  pars,
  rep = NULL,
  pars_by_sim = NULL,
  rep_by_sim = NULL
)
```

## Arguments

- sim_list:

  Simulation list with `n_yrs` and `n_sims`.

- data:

  Data list from the fitted model.

- pars:

  Parameter list at the fitted values.

- rep:

  Report list from the fitted model (default = `NULL`). Required under
  selectivity at length.

- pars_by_sim:

  List of parameter lists, one per replicate, when each replicate has
  its own parameter draw (`sim_type = "joint"` in
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md))
  (default = `NULL`, `pars` for all).

- rep_by_sim:

  List of report lists, one per replicate, used with `pars_by_sim`
  (default = `NULL`, `rep` for all).

## Value

Updated `sim_list` with `growth_args` and the growth deviation settings.
