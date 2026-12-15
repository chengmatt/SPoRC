# Set up dimensions for the operating model

Creates the `sim_list` used by the other simulation setup functions
(e.g.,
[`Setup_Sim_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md)).
This is the first function called when setting up a simulation.

## Usage

``` r
Setup_Sim_Dim(
  n_sims,
  n_yrs,
  n_pop = 1,
  n_seas = 1,
  n_regions,
  natal_region = NULL,
  n_ages,
  n_lens = NULL,
  n_obs_ages = n_ages,
  n_obs_lens = n_lens,
  n_caal_lens = n_lens,
  n_sexes,
  n_fish_fleets,
  n_srv_fleets,
  seasdur = if (n_seas == 1) 1 else rep(1/n_seas, n_seas),
  run_feedback = FALSE,
  feedback_start_yr = NULL,
  bias_correct_pe = "rec",
  bias_correct_oe = 0
)
```

## Arguments

- n_sims:

  Number of simulations (required).

- n_yrs:

  Number of years simulated (required).

- n_pop:

  Number of populations (default = `1`). Populations can have their own
  stock-recruitment relationship and natal region.

- n_seas:

  Number of seasons in a year (default = `1`).

- n_regions:

  Number of regions (required).

- natal_region:

  Natal region of each population, a vector of length `n_pop` (default =
  `NULL`). When `NULL`:

  - `n_regions = 1`: All populations are in region 1

  - `n_pop = n_regions`: One population per region (`1:n_pop`)

  - `n_pop = 1`: The population is in region 1

  Must be supplied when `n_pop > 1`, `n_regions > 1` and
  `n_pop != n_regions`.

- n_ages:

  Number of modeled ages (required).

- n_lens:

  Number of modeled length bins (default = `NULL`, lengths not
  simulated).

- n_obs_ages:

  Number of observed age bins, the columns of `AgeingError_input`
  (default = `n_ages`).

- n_obs_lens:

  Number of observed length bins, the columns of `LenBinMap_input` in
  [`Setup_Sim_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md)
  (default = `n_lens`).

- n_caal_lens:

  Number of length bins for conditional age at length, the columns of
  `CAAL_LenBinMap_input` in
  [`Setup_Sim_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md)
  (default = `n_lens`).

- n_sexes:

  Number of sexes, `1` or `2` (required).

- n_fish_fleets:

  Number of fishery fleets (required).

- n_srv_fleets:

  Number of survey fleets (required).

- seasdur:

  Duration of each season as a fraction of a year, a vector of length
  `n_seas` summing to one (default = `1` for one season, otherwise equal
  seasons).

- run_feedback:

  Whether a closed-loop simulation is run, where an estimation model and
  harvest control rule set fishing mortality each year (default =
  `FALSE`).

- feedback_start_yr:

  First year of the closed-loop feedback (default = `NULL`). Required
  when `run_feedback = TRUE`.

- bias_correct_pe:

  Which log-scale process deviations are bias corrected (default =
  `"rec"`). Options:

  - `"none"` (`0`): None

  - `"rec"` (`1`): Recruitment and initial age deviations

  - `"all"` (`2`): Recruitment, initial age and numbers at age
    deviations

  Should match `bias_correct_pe` in
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

- bias_correct_oe:

  Whether lognormal observations are simulated about their mean (`1`) or
  median (`0`) (default = `0`). Should match `bias_correct_oe` in
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Value

A `sim_list` containing:

- `n_sims`, `n_yrs`, `n_pop`, `n_regions`, `n_seas`, `n_ages`,
  `n_obs_ages`, `n_lens`, `n_obs_lens`, `n_caal_lens`, `n_sexes`,
  `n_fish_fleets`, `n_srv_fleets`:

  Dimensions supplied as inputs.

- `natal_region`:

  Natal region of each population.

- `seasdur`:

  Season durations.

- `init_iter`:

  Number of iterations for the initial age structure, `n_ages * 10`.

- `run_feedback`, `feedback_start_yr`:

  Closed-loop settings.

- `bias_correct_pe`, `bias_correct_oe`:

  Bias correction settings.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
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
