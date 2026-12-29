# Set up conventional tagging for the estimation model

Sets up the release cohorts and recapture data, the tag likelihood, the
mixing period, the release platform, which dimensions are known at
release and how recaptures are pooled, and the reporting rate blocks,
sharing and priors. Call after
[`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

## Usage

``` r
Setup_Mod_Tagging(
  input_list,
  use_conv_fish_tagging = rep(0, input_list$data$n_fish_fleets),
  conv_tag_release_indicator = NULL,
  conv_tag_max_liberty = 0,
  conv_tagged_fish = NULL,
  obs_conv_tag_fish_recap = NULL,
  conv_fish_tag_like = NULL,
  conv_tag_mixing_period = 1,
  conv_tag_t_tagging = 1,
  use_conv_tag_fishrep_prior = 0,
  conv_tag_fishrep_prior = NULL,
  conv_tag_pop_pool = as.list(1:input_list$data$n_pop),
  conv_tag_age_pool = as.list(seq_along(input_list$data$ages)),
  conv_tag_sex_pool = as.list(1:input_list$data$n_sexes),
  init_conv_tag_mort_spec = NULL,
  conv_tag_shed_spec = NULL,
  conv_tagrep_spec = "fix",
  conv_tag_fish_reporting_blocks = NULL,
  conv_fish_tag_attr = "p_a_s",
  conv_tag_release_platform = NULL,
  ...
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par`, `$map` and `$verbose`.

- use_conv_fish_tagging:

  Whether each fleet's tag recaptures are fit, `0` or `1` for each fleet
  (default = `0` for every fleet).

- conv_tag_release_indicator:

  Release region, year and season of each cohort, as a matrix
  `[n_conv_tag_cohorts x 3]` (default = `NULL`). Required when any
  `use_conv_fish_tagging = 1`.

- conv_tag_max_liberty:

  Maximum years at liberty fit, where later recaptures are ignored
  (default = `0`). Must be greater than `0` when tagging is used.

- conv_tagged_fish:

  Fish released in each cohort
  `[n_conv_tag_cohorts x n_pop x n_ages x n_sexes]` (default = `NULL`).
  Dimensions not known at release (`conv_fish_tag_attr`) put all their
  fish in index 1 and zero elsewhere.

- obs_conv_tag_fish_recap:

  Observed recaptures
  `[conv_tag_max_liberty x n_seas x n_conv_tag_cohorts x n_pop x n_regions x n_ages x n_sexes x n_fish_fleets]`
  (default = `NULL`).

- conv_fish_tag_like:

  Tag recapture likelihood (default = `NULL`). Options:

  - `"Poisson"`: Poisson

  - `"NegBin"`: Negative binomial

  - `"Multinomial_Release"`: Multinomial, conditioned on releases

  - `"Multinomial_Recapture"`: Multinomial, conditioned on recaptures

  - `"Dirichlet-Multinomial_Release"`: Dirichlet-multinomial,
    conditioned on releases

  - `"Dirichlet-Multinomial_Recapture"`: Dirichlet-multinomial,
    conditioned on recaptures

  Reporting rates are only estimated under the likelihoods conditioned
  on releases, and the overdispersion only under the negative binomial
  and Dirichlet-multinomial.

- conv_tag_mixing_period:

  Years (or seasons, in a seasonal model) after release before
  recaptures are fit, so tags can mix before they inform movement
  (default = `1`).

- conv_tag_t_tagging:

  Fraction of the season remaining at release, between 0 and 1, as a
  scalar or one value per cohort (default = `1`). `1` is the start of
  the season, `0.5` mid season and `0` the end.

- use_conv_tag_fishrep_prior:

  Whether priors are placed on the reporting rates, `0` or `1` (default
  = `0`).

- conv_tag_fishrep_prior:

  Data frame of reporting rate priors with columns `region`, `block`,
  `fleet`, `mu`, `sd` and `type`, one row per parameter (default =
  `NULL`). `type = 0` is a symmetric beta with `sd` as its
  concentration, and `type = 1` a beta with mean `mu` and standard
  deviation `sd`.

- conv_tag_pop_pool:

  Population groups whose recaptures are fit as one count, as a list of
  population indices, such as `list(1:2, 3)` (default = one group per
  population). Use `list(1:n_pop)` when population is not known at
  release.

- conv_tag_age_pool:

  Age groups whose recaptures are fit as one count, such as
  `list(1:5, 6:10)` (default = one group per age). Use `list(1:n_ages)`
  when age is not known at release.

- conv_tag_sex_pool:

  Sex groups whose recaptures are fit as one count (default = one group
  per sex). Use `list(1:n_sexes)` when sex is not known at release.

- init_conv_tag_mort_spec:

  How the initial tag-induced mortality `ln_init_conv_tag_mort` is
  estimated (default = `NULL`). Required when any fleet uses
  conventional tagging. Options:

  - `"est_all"`: One value per release event, which warns since it is
    often not identifiable

  - `"est_shared"`: One value shared across release events

  - `"fix"`: Fixed at the starting values

- conv_tag_shed_spec:

  How the chronic tag shedding rate `ln_conv_tag_shed` is estimated,
  same options as `init_conv_tag_mort_spec` (default = `NULL`). Required
  when any fleet uses conventional tagging.

- conv_tagrep_spec:

  How the reporting rates are estimated (default = `"fix"`, which
  warns). Options:

  - `"est_all"`: One per region, fleet and block

  - `"est_shared_r"`: Shared across regions within each fleet and block

  - `"est_shared_f"`: Shared across tagging fleets within each region
    and block

  - `"est_shared_r_f"`: Shared across regions and tagging fleets within
    each block

  - `"fix"`: Fixed at the starting values

  The shared options need the same blocks in every region or fleet that
  is shared. Not estimated under the likelihoods conditioned on
  recaptures.

- conv_tag_fish_reporting_blocks:

  Time blocks for the fishery reporting rates, as
  `"none_Region_r_Fleet_f"` or `"Block_b_Year_y1-y2_Region_r_Fleet_f"`,
  where `y2` may be `"terminal"` (default = `NULL`, one block per region
  and fleet).

- conv_fish_tag_attr:

  Dimensions known at release, as a scalar or one value per release
  event (default = `"p_a_s"`). Built from `"p"` (population), `"a"`
  (age) and `"s"` (sex) joined by underscores: `"p_a_s"`, `"a_s"`,
  `"p_a"`, `"p_s"`, `"a"`, `"s"`, `"p"` or `"none"`. Region and fleet
  are always kept, and a dimension not known at release is spread by the
  release platform. A dimension can only be split into several pooling
  groups if every release event knows it, otherwise its pooling argument
  is set to one group with a warning.

- conv_tag_release_platform:

  Release platform and fleet index of each cohort, as a character matrix
  `[n_conv_tag_cohorts x 2]` in the form used by
  [`Setup_Sim_Tagging`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Sim_Tagging.md)
  (default = `NULL`, the survey, fleet 1).

- ...:

  Starting values by name:

  - `ln_init_conv_tag_mort`, `ln_conv_tag_shed`: A scalar or one value
    per cohort, log scale (default = `-1000`)

  - `ln_conv_fish_tag_theta`: Log scale (default = `0`)

  - `conv_tag_fish_reporting_pars`:
    `[n_regions x max_tagrep_blocks x n_fish_fleets]`, logit scale
    (default = `0`, a reporting rate of 0.5). Fleets without tagging are
    set to `-1000`

## Value

Updated `input_list` with tagging data, parameters and mapping.

## See also

Other Model Setup:
[`Setup_Mod_Biologicals()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Biologicals.md),
[`Setup_Mod_Catch_and_F()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Catch_and_F.md),
[`Setup_Mod_Dim()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md),
[`Setup_Mod_Discard_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Discard_Comps.md),
[`Setup_Mod_FishIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_FishIdx_and_Comps.md),
[`Setup_Mod_Fishsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Fishsel_and_Q.md),
[`Setup_Mod_Movement()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Movement.md),
[`Setup_Mod_Rec()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md),
[`Setup_Mod_Retsel()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Retsel.md),
[`Setup_Mod_SrvIdx_and_Comps()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_SrvIdx_and_Comps.md),
[`Setup_Mod_Srvsel_and_Q()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Srvsel_and_Q.md),
[`Setup_Mod_Weighting()`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Weighting.md)
