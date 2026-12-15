# Set up biological inputs for the operating model

Sets up natural mortality, weight at age, maturity at age, ageing error
and the size-age transition for simulation. Call after
[`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

## Usage

``` r
Setup_Sim_Biologicals(
  sim_list,
  natmort_input,
  WAA_input,
  WAA_fish_input,
  WAA_srv_input,
  MatAA_input,
  AgeingError_input = NULL,
  AgeingError_fish_input = NULL,
  AgeingError_srv_input = NULL,
  LenBinMap_input = NULL,
  CAAL_LenBinMap_input = NULL,
  SizeAgeTrans_input = NULL,
  SizeAgeTrans_fish_input = NULL,
  SizeAgeTrans_srv_input = NULL
)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

- natmort_input:

  Natural mortality
  `[n_pop x n_regions x n_yrs x n_ages x n_sexes x n_sims]`, or with
  `n_seas` between years and ages (required). Values are annual rates,
  so mortality within a season is the rate times `seasdur`.

- WAA_input:

  Spawning weight at age
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_sims]`
  (required).

- WAA_fish_input:

  Fishery weight at age, dimensioned as `WAA_input` with `n_fish_fleets`
  before `n_sims` (required).

- WAA_srv_input:

  Survey weight at age, dimensioned as `WAA_input` with `n_srv_fleets`
  before `n_sims` (required).

- MatAA_input:

  Maturity at age, same dimensions as `WAA_input` (required). Only
  `WAA_input * MatAA_input` is used for spawning biomass, so fecundity
  at age can be supplied as `MatAA_input = fecundity / WAA_input`.
  Maturity at the first age must be `0` under `rec_lag = 0` in
  [`Setup_Sim_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md).

- AgeingError_input:

  Ageing error `[n_yrs x n_ages x n_obs_ages x n_sims]`, where rows sum
  to one (default = `NULL`, identity matrix). When the observed ages are
  a subset of the modeled ages, use a shifted identity such as
  `diag(1, n_ages)[, obs_age_index]`.

- AgeingError_fish_input:

  Fleet-specific ageing error for fishery fleets
  `[n_yrs x n_ages x n_obs_ages x n_fish_fleets x n_sims]` (default =
  `NULL`, `AgeingError_input` is used).

- AgeingError_srv_input:

  Fleet-specific ageing error for survey fleets
  `[n_yrs x n_ages x n_obs_ages x n_srv_fleets x n_sims]` (default =
  `NULL`, `AgeingError_input` is used).

- LenBinMap_input:

  Mapping of modeled length bins to observed length bins
  `[n_lens x n_obs_lens]`, as `LenBinMap` in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
  (default = `NULL`, the bins are the same).

- CAAL_LenBinMap_input:

  Which modeled length bins each conditional age at length row covers, a
  0/1 matrix `[n_lens x n_caal_lens]`, as `CAAL_LenBinMap` in
  [`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md)
  (default = `NULL`, one row per length bin).

- SizeAgeTrans_input:

  Size-age transition
  `[n_pop x n_regions x n_yrs x n_seas x n_lens x n_ages x n_sexes x n_sims]`,
  which sums to one over lengths for each age (default = `NULL`). Only
  needed when length compositions are simulated.

- SizeAgeTrans_fish_input:

  Fleet-specific size-age transition for fishery fleets, dimensioned as
  `SizeAgeTrans_input` with `n_fish_fleets` before `n_sims` (default =
  `NULL`, `SizeAgeTrans_input` is used).

- SizeAgeTrans_srv_input:

  Fleet-specific size-age transition for survey fleets, dimensioned as
  `SizeAgeTrans_input` with `n_srv_fleets` before `n_sims` (default =
  `NULL`, `SizeAgeTrans_input` is used).

## Value

Updated `sim_list` with biological inputs.

## See also

Other Simulation Setup:
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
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
