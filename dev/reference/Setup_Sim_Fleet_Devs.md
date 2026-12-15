# Set up fleet deviations for the operating model

Sets up fishing mortality, discard mortality and selectivity deviations
in the operating model. These are drawn for each replicate, and the
fleet arrays rebuilt from them, by
[`draw_sim_fleet_devs`](https://chengmatt.github.io/SPoRC/dev/reference/draw_sim_fleet_devs.md)
in
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md).
Deviations are kept at the fit over `n_cond_yrs` and drawn in the fitted
years after them.

## Usage

``` r
Setup_Sim_Fleet_Devs(
  sim_list,
  data,
  pars,
  random = NULL,
  pars_by_sim = NULL,
  F_devs_draw = c("random", "all")
)
```

## Arguments

- sim_list:

  Simulation list with `n_yrs`, `n_sims`, `Fmort`, `dmr` and the
  selectivity arrays already set.

- data:

  Data list from the fitted model.

- pars:

  Parameter list at the fitted values.

- random:

  Character vector of random effects in the fit (default = `NULL`).

- pars_by_sim:

  List of parameter lists, one per replicate, when each replicate has
  its own parameter draw (`sim_type = "joint"` in
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md))
  (default = `NULL`, `pars` for all).

- F_devs_draw:

  Which F and discard mortality deviations are drawn (default =
  `"random"`). Options:

  - `"random"`: Only when they are random effects in `random`

  - `"all"`: Also when they are fixed effects, drawn from their penalty

## Value

Updated `sim_list` with `fleet_devs_on` (which of `F`, `dmr`, `fish`,
`ret` and `srv` are drawn), `fleet_dev_data` and `fleet_dev_pars`, or
unchanged when nothing is drawn.

## Details

- Selectivity deviations are drawn wherever the fit has time-varying
  selectivity, from the process
  [`Get_PE_loglik`](https://chengmatt.github.io/SPoRC/dev/reference/Get_PE_loglik.md)
  penalizes, as growth and movement deviations are. Selectivity at
  length (`*_selex_type = 1`) is drawn at length, and selectivity at age
  is the curve read through each replicate's own size-age transition
  matrix

- F and discard mortality deviations are drawn by default only when they
  are random effects. As fixed effects, their penalty is usually a loose
  constraint (`sigmaF = 1` by default), and drawing from it would
  replace the fitted F with noise. They are kept at the fit when the
  penalty is turned off or centered on the deviations' own mean

- A penalty weighted by `Wt_F`, `Wt_D` or `*_pe_wt` is drawn as the same
  process with its variance divided by the weight

- When the operating model runs past the fit, as in a closed loop,
  selectivity deviations are drawn in those years as well. F and discard
  mortality deviations are not, since the harvest control rule sets F in
  those years

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
