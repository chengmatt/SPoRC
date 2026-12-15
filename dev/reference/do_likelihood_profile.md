# Run a likelihood profile

Fixes one parameter (or a set of its elements) at a sequence of values,
refits the model at each value, and records the joint negative
log-likelihood and every likelihood component. Profile values can be run
in sequence or in parallel.

## Usage

``` r
do_likelihood_profile(
  data,
  parameters,
  mapping,
  random = NULL,
  what,
  idx = NULL,
  min_val,
  max_val,
  inc = 0.05,
  do_par = FALSE,
  n_cores = NULL
)
```

## Arguments

- data:

  List of data inputs used for the RTMB model.

- parameters:

  Parameter list used for the RTMB model.

- mapping:

  List of parameter mappings used for the RTMB model. Elements of `what`
  that are not profiled keep their fitted map, so the profile has the
  same free parameters as the fitted model.

- random:

  Character vector of random effects (default = `NULL`). With random
  effects, `jnLL_df` is the marginal negative log-likelihood, and the
  data components should not be interpreted one by one (a warning is
  given).

- what:

  Name of the parameter to profile (required). Profiling `ln_fish_q` or
  `ln_srv_q` requires `fish_q_type` or `srv_q_type` to be `"est"` for
  the profiled fleets.

- idx:

  Elements of `parameters[[what]]` to fix at each profile value, as
  linear indices into the flattened array (default = `NULL`, for a
  scalar parameter). A warning is given if these share a map level with
  elements outside `idx`.

- min_val:

  Minimum value of the profile (required).

- max_val:

  Maximum value of the profile (required). Must not be less than
  `min_val`, which can happen when profiling a log-transformed
  parameter.

- inc:

  Increment between profile values (default = `0.05`).

- do_par:

  Whether to run the profile values in parallel (default = `FALSE`).

- n_cores:

  Number of cores to use when `do_par = TRUE` (default = `NULL`).

## Value

A named list of data frames, each with a `prof_val` column giving the
profile value. Data likelihoods are weighted as they enter `jnLL` in the
model.

- `jnLL_df`:

  Objective that was minimized (the joint negative log-likelihood, or
  the marginal when there are random effects).

- `laplace_nLL_df`:

  Laplace term of the marginal (zero without random effects).

- `agg_nLL`:

  Every component summed across its dimensions. Includes
  `laplace_nLL_df` only when `random` is set.

- Penalties and priors:

  `rec_nLL_df` (recruitment, initial age, initial sex ratio, recruitment
  level and stock-recruitment penalties together), `M_nLL_df`,
  `sel_nLL_df`, `srv_sel_block_nLL_df`, `srv_q_block_nLL_df`,
  `fish_sel_block_nLL_df`, `fish_q_block_nLL_df`, `rec_prop_nLL_df`,
  `Movement_nLL_df`, `h_nLL_df`, `NAA_state_nLL_df`, `R0_nLL_df`,
  `TagRep_nLL_df`, `Fmort_nLL_df`, `dmr_nLL_df`, `fish_q_nLL_df` and
  `srv_q_nLL_df`, with one value per profile value.

- Data likelihoods:

  `Catch_nLL_df`, `Discard_nLL_df`, `FishIdx_nLL_df` and `SrvIdx_nLL_df`
  by region, year, season and fleet; `FishAge_nLL_df`,
  `FishAgeComps_discard_nLL_df`, `FishLen_nLL_df`,
  `FishLenComps_discard_nLL_df`, `SrvAge_nLL_df` and `SrvLen_nLL_df` by
  region, year, season, sex and fleet; and `conv_fish_tag_nLL_df` by
  recapture year, recapture season, tag cohort, region and fleet.

- At-age data likelihoods:

  `CatchAA_nLL_df`, `DiscardAA_nLL_df`, `SrvIdxAA_nLL_df` and their
  `_pop` variants, summed over age and sex before the weight is applied.

- Population-specific data likelihoods:

  `Catch_pop_nLL_df`, `Discard_pop_nLL_df`, `FishIdx_pop_nLL_df` and
  `SrvIdx_pop_nLL_df` by population, region, year, season and fleet; and
  `FishAge_pop_nLL_df`, `FishAge_discard_pop_nLL_df`,
  `FishLen_pop_nLL_df`, `FishLen_discard_pop_nLL_df`,
  `SrvAge_pop_nLL_df` and `SrvLen_pop_nLL_df` by population, region,
  year, season, sex and fleet.

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
[`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md),
[`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md),
[`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md),
[`get_idx_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits.md),
[`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md),
[`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md),
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
