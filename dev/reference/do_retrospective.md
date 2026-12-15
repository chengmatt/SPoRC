# Run a retrospective analysis

Refits the model with the terminal years removed one peel at a time, and
returns spawning stock biomass and recruitment from each peel. Data lags
and Francis reweighting can be applied within each peel, and peels can
be run in sequence or in parallel.

## Usage

``` r
do_retrospective(
  n_retro,
  data,
  parameters,
  mapping,
  random = NULL,
  do_par,
  n_cores,
  newton_loops = 3,
  do_francis = FALSE,
  n_francis_iter = NULL,
  nlminb_control = list(iter.max = 1e+05, eval.max = 1e+05, rel.tol = 1e-15),
  do_sdrep = FALSE,
  fishidx_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishage_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishlen_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishage_discard_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  fishlen_discard_datalag = array(0, dim = c(data$n_regions, data$n_fish_fleets)),
  srvidx_datalag = array(0, dim = c(data$n_regions, data$n_srv_fleets)),
  srvage_datalag = array(0, dim = c(data$n_regions, data$n_srv_fleets)),
  srvlen_datalag = array(0, dim = c(data$n_regions, data$n_srv_fleets)),
  fishidx_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishage_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishlen_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_fish_fleets)),
  fishage_discard_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions,
    data$n_fish_fleets)),
  fishlen_discard_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions,
    data$n_fish_fleets)),
  srvidx_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_srv_fleets)),
  srvage_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_srv_fleets)),
  srvlen_pop_datalag = array(0, dim = c(data$n_pop, data$n_regions, data$n_srv_fleets)),
  conv_tag_datalag = 0,
  return_models = FALSE
)
```

## Arguments

- n_retro:

  Number of retrospective peels (required). `0` fits the full data only.

- data:

  List of data inputs used for the RTMB model.

- parameters:

  Parameter list used for the RTMB model.

- mapping:

  List of parameter mappings used for the RTMB model.

- random:

  Character vector of random effects (default = `NULL`).

- do_par:

  Whether to run the peels in parallel, `TRUE` or `FALSE` (required).

- n_cores:

  Number of cores to use (required when `do_par = TRUE`).

- newton_loops:

  Number of Newton steps taken after
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) in each fit (default
  = `3`).

- do_francis:

  Whether to apply Francis reweighting within each peel (default =
  `FALSE`). See
  [`run_francis`](https://chengmatt.github.io/SPoRC/dev/reference/run_francis.md).

- n_francis_iter:

  Number of Francis reweighting iterations (default = `NULL`, required
  when `do_francis = TRUE`).

- nlminb_control:

  Control list for
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html) (default =
  `list(iter.max = 1e5, eval.max = 1e5, rel.tol = 1e-15)`). Not
  currently used, so each peel is fit with the
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md)
  defaults.

- do_sdrep:

  Whether to run `RTMB::sdreport()` on each peel and return `pdHess` and
  `max_grad` (default = `FALSE`).

- fishidx_datalag:

  Lag in years for the fishery index `[n_regions x n_fish_fleets]`
  (default = zeros). A lag of `k` removes the last `k` years of these
  data from each peel, which mimics data that arrive after the terminal
  year. The other `_datalag` arguments work the same way.

- fishage_datalag:

  Lag in years for fishery age compositions
  `[n_regions x n_fish_fleets]` (default = zeros).

- fishlen_datalag:

  Lag in years for fishery length compositions
  `[n_regions x n_fish_fleets]` (default = zeros).

- fishage_discard_datalag:

  Lag in years for fishery discard age compositions
  `[n_regions x n_fish_fleets]` (default = zeros).

- fishlen_discard_datalag:

  Lag in years for fishery discard length compositions
  `[n_regions x n_fish_fleets]` (default = zeros).

- srvidx_datalag:

  Lag in years for the survey index `[n_regions x n_srv_fleets]`
  (default = zeros).

- srvage_datalag:

  Lag in years for survey age compositions `[n_regions x n_srv_fleets]`
  (default = zeros).

- srvlen_datalag:

  Lag in years for survey length compositions
  `[n_regions x n_srv_fleets]` (default = zeros).

- fishidx_pop_datalag:

  Lag in years for the fishery index by population
  `[n_pop x n_regions x n_fish_fleets]` (default = zeros).

- fishage_pop_datalag:

  Lag in years for fishery age compositions by population
  `[n_pop x n_regions x n_fish_fleets]` (default = zeros).

- fishlen_pop_datalag:

  Lag in years for fishery length compositions by population
  `[n_pop x n_regions x n_fish_fleets]` (default = zeros).

- fishage_discard_pop_datalag:

  Lag in years for fishery discard age compositions by population
  `[n_pop x n_regions x n_fish_fleets]` (default = zeros).

- fishlen_discard_pop_datalag:

  Lag in years for fishery discard length compositions by population
  `[n_pop x n_regions x n_fish_fleets]` (default = zeros).

- srvidx_pop_datalag:

  Lag in years for the survey index by population
  `[n_pop x n_regions x n_srv_fleets]` (default = zeros).

- srvage_pop_datalag:

  Lag in years for survey age compositions by population
  `[n_pop x n_regions x n_srv_fleets]` (default = zeros).

- srvlen_pop_datalag:

  Lag in years for survey length compositions by population
  `[n_pop x n_regions x n_srv_fleets]` (default = zeros).

- conv_tag_datalag:

  Lag in years for conventional tagging data (default = `0`). Tag
  cohorts released in the last `conv_tag_datalag` years are removed from
  each peel.

- return_models:

  Whether to also return the fitted model from each peel (default =
  `FALSE`).

## Value

A data frame of retrospective spawning stock biomass and recruitment,
with class `sporc_retro` so it can be passed to
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). Columns:

- `Pop`, `Region`, `Year`: Population, region and year index

- `value`: Estimated value

- `Type`: `"SSB"` or `"Recruitment"`

- `peel`: Peel number (0 = full data, 1 = 1-year peel, etc.)

- `pdHess`, `max_grad`: Whether the Hessian is positive definite, and
  the maximum absolute gradient of the fixed effects (only when
  `do_sdrep = TRUE`)

When `return_models = TRUE`, a list with `retro_df` (the data frame
above) and `retro_models` (the fitted models, named `peel_0`, `peel_1`,
etc.).

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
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
