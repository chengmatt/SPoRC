# Extract simulated data into SPoRC estimation model format

Subsets the biological, tagging, fishery and survey arrays of a
simulation environment to years `1:y` and replicate `sim`, for use in
[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md)
and
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md).
The `Use*` indicators are set to 1 where an observation is present and
positive.

## Usage

``` r
simulation_data_to_SPoRC(sim_env, y, sim)
```

## Arguments

- sim_env:

  Simulation environment or list from
  [`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md)
  or
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md).

- y:

  Last year to extract, so years `1:y` are kept.

- sim:

  Simulation replicate to extract.

## Value

A named list, with `y` years in every year dimension:

- Biologicals:

  `WAA` `[n_pop x n_regions x y x n_seas x n_ages x n_sexes]`,
  `WAA_fish` and `WAA_srv` (with a fleet dimension), `MatAA`,
  `SizeAgeTrans`, `AgeingError` `[y x n_ages x n_obs_ages]`,
  `AgeingError_fish` and `AgeingError_srv` (`NULL` when fleets share one
  matrix), `LenBinMap` and `CAAL_LenBinMap`.

- Tagging:

  `use_conv_fish_tagging`, `conv_tag_release_indicator`,
  `obs_conv_tag_fish_recap`, `conv_tagged_fish`, `conv_tagged_fish_attr`
  and `n_tag_cohorts`, for cohorts released in `1:y` (`NULL` under
  `use_conv_fish_tagging = 0`).

- Catch, discards and indices:

  `ObsCatch`, `ObsDiscard`, `ObsFishIdx` and `ObsSrvIdx`, with their
  observation error (`ln_sigmaC`, `ln_sigmaD` or `_SE`) and `Use`
  arrays. An index with a coefficient of variation (`FishIdx_CV` or
  `SrvIdx_CV`) has a `_SE` of that times the observed index, for years
  outside of its covariance.

- Compositions:

  Fishery and survey age and length compositions (`ObsFishAgeComps`,
  `ObsSrvLenComps`, and so on), with their `ISS_*` and `Use*` arrays.
  Fishery compositions also have `_discard` versions. Length
  compositions are `NULL` when there is no size-age transition matrix.

- Conditional age-at-length:

  `ObsFish_caal` and `ObsSrv_caal`, with their `ISS_*` and `Use*`
  arrays.

- At-age data:

  `ObsCatchAA`, `ObsDiscardAA` and `ObsSrvIdxAA`, with their `_SE`
  arrays and the operating model's own `Use` arrays, since a normal draw
  can be at or below zero. `NULL` when none are simulated.

Each fishery and survey data source also has a population-specific
(`_pop`) version.

## See also

[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_SrvIdx_and_Comps`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md),
[`Simulate_Pop_Static`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md)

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
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
