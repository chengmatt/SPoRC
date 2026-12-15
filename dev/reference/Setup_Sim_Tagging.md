# Set up conventional tagging for the operating model

Sets up the release cohorts, release platform, timing of tagging,
tag-induced mortality, chronic shedding, the recapture likelihood and
reporting rates, and builds the recapture containers. Call after
[`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

## Usage

``` r
Setup_Sim_Tagging(
  sim_list,
  n_tags = NULL,
  n_tags_rel_input = NULL,
  use_conv_fish_tagging = 0,
  conv_tag_max_liberty = sim_list$n_ages/2,
  conv_tag_release_indicator = expand.grid(regions = 1:sim_list$n_regions, tag_years =
    1:sim_list$n_yrs, tag_seas = 1:sim_list$n_seas),
  conv_tag_release_platform = default_tag_release_platform(conv_tag_release_indicator),
  conv_tag_t_tagging = 1,
  ln_init_conv_tag_mort = -1000,
  ln_conv_tag_shed = -1000,
  conv_fish_tag_attr = "p_a_s",
  conv_tag_fish_reporting_input = array(0.5, dim = c(sim_list$n_regions, sim_list$n_yrs,
    sim_list$n_fish_fleets, sim_list$n_sims)),
  conv_fish_tag_like = 0,
  ln_conv_fish_tag_theta = log(1),
  conv_tag_pop_pool = NULL,
  conv_tag_age_pool = NULL,
  conv_tag_sex_pool = NULL,
  conv_tagged_fish_input = NULL
)
```

## Arguments

- sim_list:

  Simulation list from
  [`Setup_Sim_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Dim.md).

- n_tags:

  Number of tags released in each release event (default = `NULL`).
  Cannot be given together with `n_tags_rel_input`.

- n_tags_rel_input:

  Number of tags released in each cohort, in place of `n_tags` (default
  = `NULL`).

- use_conv_fish_tagging:

  Whether fishery tag recaptures are simulated, `0` or `1` (default =
  `0`).

- conv_tag_max_liberty:

  Maximum years at liberty tracked for each cohort (default =
  `n_ages / 2`).

- conv_tag_release_indicator:

  Data frame of release cohorts with columns `regions`, `tag_years` and
  `tag_seas` (default = every combination of region, year and season).

- conv_tag_release_platform:

  Release platform and fleet index of each cohort, as a character matrix
  `[n_conv_tag_cohorts x 2]` in the same row order as
  `conv_tag_release_indicator` (default = `"survey"`, fleet `1`).
  Options for the platform:

  - `"population"`: Tags released into the population, independent of
    any sampling, with `fleet = NA`

  - `"fishery"`: Tags released through the fishery fleet named in
    `fleet`

  - `"survey"`: Tags released through the survey fleet named in `fleet`

- conv_tag_t_tagging:

  Fraction of the season remaining at release, between 0 and 1, as a
  scalar or one value per release event (default = `1`). `1` is the
  start of the season, `0.5` mid season and `0` the end.

- ln_init_conv_tag_mort:

  Tag-induced mortality at release, log scale, as a scalar or one value
  per release event (default = `-1000`, effectively none).

- ln_conv_tag_shed:

  Annual chronic tag shedding rate, log scale, as a scalar or one value
  per release event (default = `-1000`, effectively none).

- conv_fish_tag_attr:

  Dimensions known at release and kept at recapture, as a scalar or one
  value per release event (default = `"p_a_s"`). Built from `"p"`
  (population), `"a"` (age) and `"s"` (sex) joined by underscores:
  `"p_a_s"`, `"a_s"`, `"p_a"`, `"p_s"`, `"a"`, `"s"`, `"p"` or `"none"`.
  Region and fleet are always kept.

- conv_tag_fish_reporting_input:

  Fishery tag reporting rates, the probability a recaptured tag is
  reported `[n_regions x n_yrs x n_fish_fleets x n_sims]` (default =
  `0.5`).

- conv_fish_tag_like:

  Tag recapture likelihood (default = `0`). Options:

  - `"Poisson"` (`0`): Poisson

  - `"NegBin"` (`1`): Negative binomial

  - `"Multinomial_Release"` (`2`): Multinomial, conditioned on releases

  - `"Multinomial_Recapture"` (`3`): Multinomial, conditioned on
    recaptures

  - `"Dirichlet-Multinomial_Release"` (`4`): Dirichlet-multinomial,
    conditioned on releases

  - `"Dirichlet-Multinomial_Recapture"` (`5`): Dirichlet-multinomial,
    conditioned on recaptures

- ln_conv_fish_tag_theta:

  Overdispersion for the negative binomial and Dirichlet-multinomial
  likelihoods, log scale (default = `log(1)`).

- conv_tag_pop_pool:

  Population groups whose recaptures the estimation model fits as one
  count, as a list of population indices (default = `NULL`, one group
  per population). A negative binomial is drawn once per group, as in
  [`Setup_Mod_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Tagging.md).

- conv_tag_age_pool:

  Age groups whose recaptures the estimation model fits as one count
  (default = `NULL`, one group per age).

- conv_tag_sex_pool:

  Sex groups whose recaptures the estimation model fits as one count
  (default = `NULL`, one group per sex).

- conv_tagged_fish_input:

  Released tags by event, population, age and sex
  `[n_tag_rel_events x n_pop x n_ages x n_sexes]`, as `conv_tagged_fish`
  in the estimation model (default = `NULL`). An event given here is
  released as given, while an event left `NA` is spread over
  populations, ages and sexes by the release platform's selected
  abundance.
  [`simulation_self_test`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
  and
  [`condition_closed_loop_simulations`](https://chengmatt.github.io/SPoRC/dev/reference/condition_closed_loop_simulations.md)
  pass the releases of the fitted model.

## Value

Updated `sim_list` with tagging inputs and empty containers for tagged
fish, tags available for recapture and recaptures.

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
[`Setup_sim_env()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
[`Simulate_Pop_Static()`](https://chengmatt.github.io/SPoRC/dev/reference/Simulate_Pop_Static.md),
[`run_annual_cycle()`](https://chengmatt.github.io/SPoRC/dev/reference/run_annual_cycle.md),
[`simulation_data_to_SPoRC()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_data_to_SPoRC.md),
[`simulation_self_test()`](https://chengmatt.github.io/SPoRC/dev/reference/simulation_self_test.md)
