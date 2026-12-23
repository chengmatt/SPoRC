# Set up movement deviations for the operating model

Sets up what each replicate needs to rebuild movement from its own
deviations, including the fit's movement settings, deviation map,
process error and correlation parameters,
[`Get_Movement`](https://chengmatt.github.io/SPoRC/dev/reference/Get_Movement.md)
arguments and fitted deviations. When the fit penalizes its own movement
deviations,
[`draw_sim_move_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_move_devs.md)
keeps the fit's values over `n_cond_yrs` and draws the years after them
in
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md).
When a dsem holds or links them,
[`Setup_Sim_DSEM`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_DSEM.md)
draws them instead. Nothing is set up when the fit has no movement
deviations or movement is fixed.

## Usage

``` r
Setup_Sim_Movement(sim_list, data, pars, pars_by_sim = NULL)
```

## Arguments

- sim_list:

  Simulation list with `n_yrs`, `n_sims` and `expm_nsub`.

- data:

  Data list from the fitted model.

- pars:

  Parameter list at the fitted values.

- pars_by_sim:

  List of parameter lists, one per replicate, when each replicate has
  its own parameter draw (`sim_type = "joint"` in
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md))
  (default = `NULL`, `pars` for all).

## Value

Updated `sim_list` with `move_args` and the movement deviation settings.
