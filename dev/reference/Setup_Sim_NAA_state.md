# Set up state-space numbers at age in the operating model

Turns on process error in the numbers at age (the state) for a simulated
population. The deterministic mortality and ageing step is computed
first, and the numbers are then multiplied by \\\exp(\eta)\\, with
\\\eta\\ drawn from the process described here. The arguments follow the
state-space options in
[`Setup_Mod_Biologicals`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
so a simulated population and the model fit to it are set up the same
way.

## Usage

``` r
Setup_Sim_NAA_state(
  sim_list,
  NAA_re = "none",
  sigmaNAA = 0.3,
  rho_age = 0,
  rho_year = 0,
  rho_cohort = 0,
  NAA_re_pop = "iid",
  NAA_re_region = "iid",
  NAA_re_sex = "iid",
  NAA_re_season = "iid",
  pop_corr = 0,
  region_corr = 0,
  sex_corr = 0,
  season_corr = 0,
  NAA_re_ages = NULL,
  NAA_re_years = NULL,
  NAA_re_seasons = "annual",
  naa_eta_input = NULL
)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

- NAA_re:

  State-space process for the numbers at age (default = `"none"`).
  Options:

  - `"none"` (`0`): Deterministic numbers at age (state turned off)

  - `"iid"` (`1`): Independent innovations

  - `"1dar1_a"` (`2`): AR1 across ages

  - `"1dar1_y"` (`3`): AR1 across years

  - `"2dar1"` (`4`): Separable AR1 across ages and years

  - `"3dcond"` (`5`): Correlated across age, year and cohort, with
    `sigmaNAA` the conditional sd

  - `"3dmarg"` (`6`): Correlated across age, year and cohort, with
    `sigmaNAA` the marginal sd

- sigmaNAA:

  Sd of the innovations, as `exp(ln_sigmaNAA)` in the estimation model
  (default = `0.3`). This is the conditional sd, except under
  `"3dmarg"`. Under the AR1 forms, the marginal sd is larger by
  \\1/\sqrt{1 - \rho^2}\\ for each correlated dimension.

- rho_age:

  Correlation across ages, between -1 and 1 (default = `0`). Only read
  by the forms that correlate ages.

- rho_year:

  Correlation across years, between -1 and 1 (default = `0`). Only read
  by the forms that correlate years.

- rho_cohort:

  Correlation across cohorts, between -1 and 1 (default = `0`). Only
  read by `"3dcond"` and `"3dmarg"`.

- NAA_re_pop:

  Correlation of the innovations across populations (default = `"iid"`).
  Options:

  - `"iid"` (`0`): Independent

  - `"us"` (`1`): Unstructured correlation, from `pop_corr`

- NAA_re_region:

  Correlation of the innovations across regions, with the options of
  `NAA_re_pop` (default = `"iid"`).

- NAA_re_sex:

  Correlation of the innovations across sexes, with the options of
  `NAA_re_pop` (default = `"iid"`).

- NAA_re_season:

  Correlation of the innovations across seasons, with the options of
  `NAA_re_pop` (default = `"iid"`).

- pop_corr:

  Correlations across populations under `NAA_re_pop = "us"`, a vector of
  length \\n(n-1)/2\\ filling the lower triangle by column (default =
  `0`). A single value is recycled.

- region_corr:

  Correlations across regions under `NAA_re_region = "us"`, as
  `pop_corr` (default = `0`).

- sex_corr:

  Correlations across sexes under `NAA_re_sex = "us"`, as `pop_corr`
  (default = `0`).

- season_corr:

  Correlations across seasons under `NAA_re_season = "us"`, as
  `pop_corr` (default = `0`).

- NAA_re_ages:

  Age indices the state covers (default = `NULL`, the second age
  onward).

- NAA_re_years:

  Year indices the state covers (default = `NULL`, the second year
  onward).

- NAA_re_seasons:

  Seasons the state covers (default = `"annual"`). Options:

  - `"annual"`: Season 1 only, with deterministic numbers between
    seasons

  - `"all"`: The start of every season

  - An integer vector: Those seasons

- naa_eta_input:

  Log-scale state innovations
  `[n_pop x n_regions x n_cond_yrs x n_seas x n_ages x n_sexes x n_sims]`
  (default = `NULL`, every year drawn). Supplying a fit's own
  innovations (\\\ln N - \ln \hat{N}\\) makes the operating model
  reproduce that fit's numbers at age. Years beyond `n_cond_yrs` are
  still drawn, as a closed loop past the data needs.

## Value

Updated `sim_list` with the state-space settings.

## See also

Other Simulation Setup:
[`Setup_Sim_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Biologicals.md),
[`Setup_Sim_Containers()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Containers.md),
[`Setup_Sim_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md),
[`Setup_Sim_Fishing()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fishing.md),
[`Setup_Sim_Fleet_Devs()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Fleet_Devs.md),
[`Setup_Sim_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Rec.md),
[`Setup_Sim_Survey()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Survey.md),
[`Setup_Sim_Tagging()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md),
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
