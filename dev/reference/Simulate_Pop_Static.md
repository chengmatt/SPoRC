# Simulate a population without feedback

Simulates a spatial, sex- and age-structured population with no feedback
loop, so fishing mortality is fixed as supplied in `sim_list`. This sets
up the simulation environment with
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)
and runs
[`run_annual_cycle`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md)
over all years and replicates.

## Usage

``` r
Simulate_Pop_Static(sim_list, output_path = NULL)
```

## Arguments

- sim_list:

  Simulation list from the `Setup_Sim_*` functions.

- output_path:

  Path to save the output list as an RDS file (default = `NULL`, not
  saved).

## Value

List of simulated values and outputs, with replicates last:

- Population:

  `NAA`, `NAA0`, `SSB`, `Dynamic_SSB0`, `eff_SSB`, `Rec`, `ZAA`,
  `tot_FAA` and the biological inputs the operating model ran on.

- Deviations:

  `ln_RecDevs`, `ln_InitDevs`, `naa_eta`, `ln_fish_q_devs`,
  `ln_srv_q_devs`, `ln_F_devs`, `logit_dmr_devs`, `ln_fishsel_devs`,
  `ln_retsel_devs`, `ln_srvsel_devs` and their `_bin_devs`, `move_devs`,
  `ln_growth_devs` and `ln_growth_semipar_devs`, named as in the
  estimation model and `NULL` where none were drawn.

- Fishery:

  True and observed catch, discards and indices (`TrueCatch`,
  `ObsCatch`, `ObsFishIdx`, ...), compositions, and the true catch and
  discards at age and length (`CAA`, `CAL`, `DAA`, `DAL`).

- Survey:

  True and observed indices, compositions, and the true index at age and
  length (`SrvIAA`, `SrvIAL`).

- At-age data:

  `CatchAA`, `DiscardAA` and `SrvIdxAA` as `True*` and `Obs*`, with
  their `Use*` indicators and `_SE` arrays.

- Tagging:

  Tag releases, availability, and predicted and observed recaptures.

- Dimensions:

  `n_regions`, `n_pop`, `n_yrs`, `n_ages` and the other dimensions.
  `n_years` is a copy of `n_yrs`.

Observed data also have population-specific (`_pop`) versions.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
