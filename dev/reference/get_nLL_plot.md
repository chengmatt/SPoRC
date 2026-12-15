# Plot negative log likelihood components across models

Plots and tabulates the negative log likelihood (nLL) components of one
or more SPoRC models. Likelihood weights in the data list are applied
first, so values are each component's contribution to the joint nLL, and
components equal to zero are left out. For a model with random effects,
the total shown is the marginal nLL (`Marginal nLL`) rather than `jnLL`,
and the Laplace term (marginal minus `jnLL`) is shown with the other
components.

## Usage

``` r
get_nLL_plot(data, rep, model_names)
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`),
  used for the likelihood weights (`Wt_Catch`, `Wt_F`, `Wt_Rec`,
  `Wt_Init_Rec`, `Wt_Tagging`, `Wt_SrvIdx`, `Wt_FishIdx`, and the
  population-specific catch and index weights).

- rep:

  List of length `n_models` of SPoRC report lists. Use `obj$rep` from
  [`fit_model`](https://chengmatt.github.io/SPoRC/dev/reference/fit_model.md),
  since the marginal nLL and Laplace term are added there and are not in
  `obj$report()`.

- model_names:

  Character vector of length `n_models` with a name for each model, used
  for the facets.

## Value

An unnamed list of two elements:

1.  A bar chart (`ggplot`) of each nLL component, faceted by model and
    colored by type (prior, penalty, catch, index, age, length, tagging,
    and the total)

2.  A table (`ggdraw`) of the same values, with one row per model and
    one column per component. `NULL` when `gridExtra` or `cowplot` is
    not installed

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
[`get_caal_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_caal_fits.md),
[`get_catch_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_catch_fits_plot.md),
[`get_comp_prop()`](https://chengmatt.github.io/SPoRC/dev/reference/get_comp_prop.md),
[`get_idx_fits()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits.md),
[`get_idx_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_idx_fits_plot.md),
[`get_model_rep_from_mcmc()`](https://chengmatt.github.io/SPoRC/dev/reference/get_model_rep_from_mcmc.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  out <- get_nLL_plot(
    data        = list(data1, data2),
    rep         = list(rep1, rep2),
    model_names = c("Base", "Sensitivity")
  )
  out[[1]]  # bar chart
  out[[2]]  # table
} # }
```
