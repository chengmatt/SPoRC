# Generate conventional tag recaptures from fisheries for a year

For each tag cohort and recovery season in year `y`, moves and kills the
tagged fish, computes predicted recaptures from the Baranov catch
equation, and draws observed recaptures with
[`simulate_conv_tag_fish_recaptures`](https://chengmatt.github.io/SPoRC/dev/reference/simulate_conv_tag_fish_recaptures.md).
Each season follows the same steps as
[`get_tagging_observation_model`](https://chengmatt.github.io/SPoRC/dev/reference/get_tagging_observation_model.md)
in the estimation model, including initial tag mortality, chronic
shedding, partial-season releases (`conv_tag_t_tagging`), reporting
rates and the state-space numbers at age factor. Note that recaptures
come from the retained catch only.

## Usage

``` r
generate_fishery_conv_tags_recap(y, sim, sim_env)
```

## Arguments

- y:

  Year index.

- sim:

  Replicate index.

- sim_env:

  Simulation environment from
  [`Setup_sim_env`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_sim_env.md),
  modified in place (`conv_tag_fish_avail`, `pred_conv_tag_fish_recap`,
  `obs_conv_tag_fish_recap`, `conv_tag_fish_surv` and
  `conv_tag_fish_reported`).

## Value

`invisible(NULL)`. `sim_env` is modified in place.
