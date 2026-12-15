# Run a jitter analysis

Refits the model from starting values perturbed with additive normal
noise, to check whether the optimizer converges to the same minimum. For
each jitter, the model is fit with
[`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html) (followed by
optional Newton steps), and spawning stock biomass, recruitment and
convergence diagnostics are recorded. Jitters can be run in sequence or
in parallel.

## Usage

``` r
do_jitter(
  data,
  parameters,
  mapping,
  random = NULL,
  sd,
  n_jitter,
  n_newton_loops = 0,
  do_par,
  n_cores,
  par_vec = NULL,
  jitter_random = FALSE,
  return_start_values = FALSE
)
```

## Arguments

- data:

  List of data inputs used for the RTMB model.

- parameters:

  Parameter list used for the RTMB model.

- mapping:

  List of parameter mappings used for the RTMB model.

- random:

  Character vector of random effects (default = `NULL`).

- sd:

  Standard deviation of the additive normal jitter (required).

- n_jitter:

  Number of jitters to do (required).

- n_newton_loops:

  Number of Newton steps taken after
  [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) (default = `0`).

- do_par:

  Whether to run the jitters in parallel, `TRUE` or `FALSE` (required).

- n_cores:

  Number of cores to use (required when `do_par = TRUE`).

- par_vec:

  Starting values to jitter around (default = `NULL`, the model's own
  start). Either the fixed-effect vector (`length(obj$par)`, such as
  `fit$optim$par`) or the joint fixed and random vector
  (`length(obj$env$par)`, such as `fit$env$last.par.best`). If the MLE
  is supplied, the jitter is initialized at the MLE.

- jitter_random:

  Whether the random effects are jittered as well (default = `FALSE`).
  The random effects only set the starting point of the inner Laplace
  solve, which otherwise starts from the random effects in `par_vec` (or
  the model's own start).

- return_start_values:

  Whether to also return the starting values of each jitter (default =
  `FALSE`).

## Value

A data frame of spawning stock biomass and recruitment from each jitter,
with columns:

- `Pop`, `Region`, `Year`: Population, region and year index

- `value`: Estimated value

- `Type`: `"SSB"` or `"Recruitment"`

- `jitter`: Jitter index

- `Hessian`: Whether the Hessian is positive definite

- `jnLL`: Objective that was minimized (the marginal negative
  log-likelihood when there are random effects)

- `Max_Gradient`: Maximum absolute gradient of the fixed effects

When `return_start_values = TRUE`, a list with:

- `jitter_df`:

  The data frame above.

- `start_values`:

  Matrix of starting values, with one row per jitter and one column per
  element of the joint parameter vector (`obj$env$par`). Passing row `i`
  back as `par_vec` with `sd = 0` and `n_jitter = 1` repeats jitter `i`.

## See also

Other Model Diagnostics:
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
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
