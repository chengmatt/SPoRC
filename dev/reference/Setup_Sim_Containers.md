# Set up containers for the operating model

Sets up the zero-filled arrays the operating model writes into,
dimensioned from `sim_list`. Call after
[`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md)
and before running the operating model.

## Usage

``` r
Setup_Sim_Containers(sim_list)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

## Value

Updated `sim_list` with the containers:

- Biological:

  `NAA`, `NAA_bef`, `NAA_aft` (before and after fishing) and `NAA0`
  (unfished, for dynamic \\B_0\\)
  `[n_pop x n_regions x (n_yrs + 1) x n_seas x n_ages x n_sexes x n_sims]`,
  where the extra year holds the numbers after the final year; `ZAA`
  over `n_yrs`; `Rec`, `SSB`, `Dynamic_SSB0`, `Total_Biom` and
  `ln_RecDevs` `[n_pop x n_regions x n_yrs x n_sims]`; `eff_SSB`
  `[n_pop x n_yrs x n_sims]`; and `ln_InitDevs`
  `[n_pop x n_regions x (n_ages - 1) x n_sexes x n_sims]`.

- Fishery:

  `ObsCatch`, `TrueCatch`, `ObsFishIdx`, `TrueFishIdx`, `ObsDiscard` and
  `TrueDiscard` `[n_regions x n_yrs x n_seas x n_fish_fleets x n_sims]`;
  the age and length compositions (`ObsFishAgeComps`, `ObsFishLenComps`
  and their `_discard` versions) and conditional age-at-length
  (`ObsFish_caal`); the at-age data (`TrueCatchAA`, `ObsCatchAA`,
  `TrueDiscardAA`, `ObsDiscardAA`); and the true catch and discards at
  age and length (`CAA`, `DAA`, `CAL`, `DAL`)
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fish_fleets x n_sims]`,
  with `n_lens` in place of `n_ages` for length.

- Survey:

  `ObsSrvIdx` and `TrueSrvIdx`
  `[n_regions x n_yrs x n_seas x n_srv_fleets x n_sims]`;
  `ObsSrvAgeComps`, `ObsSrvLenComps`, `ObsSrv_caal`, `TrueSrvIdxAA` and
  `ObsSrvIdxAA`; and the true index at age and length (`SrvIAA`,
  `SrvIAL`)
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_srv_fleets x n_sims]`.

The catch, discard, index, composition and at-age containers also have a
population-specific (`_pop`) version with a leading `n_pop` dimension.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_NAA_state()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_NAA_state.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
