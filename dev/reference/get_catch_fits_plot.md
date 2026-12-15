# Plot catch and discard fits across models

Plots observed catch and discards (points with 95% lognormal intervals)
against the predicted values of one or more SPoRC models (lines colored
by model), for both the pooled and population-specific series. Pooled
predictions are summed across populations, and years where the
observation is zero are left out.

## Usage

``` r
get_catch_fits_plot(data, rep, model_names)
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`),
  used for the observed catch and discards (`ObsCatch`, `ObsDiscard` and
  their `_pop` forms) and their weights (`Wt_Catch`, `Wt_Discard`,
  etc.), which scale the interval widths.

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`), used for
  `PredCatch`, `PredDiscard` and their `_pop` forms
  `[n_pop x n_regions x n_yrs x n_seas x n_fish_fleets]`, and for
  `ln_sigmaC` and `ln_sigmaC_pop`.

- model_names:

  Character vector of length `n_models` with a name for each model, used
  in the legend.

## Value

An unnamed list of four `ggplot` objects:

1.  Pooled catch fits, faceted by season and fleet, and by region

2.  Population-specific catch fits, faceted by population, season and
    fleet, and by region

3.  Pooled discard fits

4.  Population-specific discard fits

An element is `NULL` when its data source is not used (`UseCatch`,
`UseCatch_pop`, `UseDiscard` or `UseDiscard_pop` has no 1s in the first
model).

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
[`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md),
[`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md),
[`get_idx_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits.md),
[`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md),
[`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md),
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
