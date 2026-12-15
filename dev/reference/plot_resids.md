# Plot OSA residuals

Plots the one-step-ahead residuals from
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
as QQ plots with the standard deviation of normalized residuals (SDNR),
along with a bubble plot of residual size and sign for compositions, or
residuals over years for index, catch and dsem covariate data. Tagging
residuals are only shown as QQ plots. Panels are split by region and
sex, and by fleet, population, season or covariate when the residuals
have more than one of these.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the output
of
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
gives the same plots.

## Usage

``` r
plot_resids(osa_results)

# S3 method for class 'sporc_osa'
plot(x, ...)
```

## Arguments

- osa_results:

  Output of
  [`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md).

- x:

  Residuals from
  [`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md).
  `plot(x)` draws the same two plots.

- ...:

  Not used.

## Value

A list of plots: `sdnr_plot` (QQ plot) first, then `bubble_plot`
(compositions) or `resid_plot` (index, catch and dsem covariates).
Tagging residuals return a list with only the QQ plot.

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
[`get_retrospective_relative_difference()`](https://chengmatt.github.io/SPoRC/dev/reference/get_retrospective_relative_difference.md)
