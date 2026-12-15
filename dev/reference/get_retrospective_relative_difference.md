# Get relative differences from the terminal year of a retrospective analysis

Computes the relative difference of each peel from the full-data model
(the peel's estimate minus the full-data estimate, divided by the
full-data estimate) for spawning stock biomass and recruitment.

## Usage

``` r
get_retrospective_relative_difference(retro_data)
```

## Arguments

- retro_data:

  Data frame from
  [`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md)
  (the `retro_df` element when `return_models = TRUE`).

## Value

A data frame with columns `Pop` and `Region` (as labels such as
`"Region 1"`), `Year`, `Type` (`"SSB"` or `"Recruitment"`), `peel` (peel
number, as character), and `rd` (relative difference from the full-data
model, `NA` for years a peel removed).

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
[`get_nLL_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md),
[`get_osa()`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
[`get_retrospective_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_plot.md),
[`plot_resids()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md)
