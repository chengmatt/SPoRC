# Runs test for residual randomness

Runs a Wald-Wolfowitz runs test on the signs of a residual series, and
computes three-sigma control limits that can be used to identify
residual outliers. A small p value (e.g., below 0.05) suggests that the
residuals are not random and may be autocorrelated.

## Usage

``` r
do_runs_test(x, type = NULL, mixing = "two.sided")
```

## Arguments

- x:

  Numeric vector of residuals.

- type:

  Center of the three-sigma control limits (default = `NULL`, treated as
  `"resid"`). `"resid"` assumes a mean of zero, while any other value
  uses the mean of `x`. The runs test itself always counts runs of signs
  around zero.

- mixing:

  Alternative hypothesis for the runs test (default = `"two.sided"`).
  Options:

  - `"two.sided"`: Tests for both positive and negative autocorrelation

  - `"less"`: Left-tailed test for positive autocorrelation

## Value

A list containing:

- `sig3lim`:

  Lower and upper three-sigma control limits.

- `p.runs`:

  P value from the runs test, rounded to three digits. Set to 0.001 when
  the residuals all have the same sign or there are too few runs.

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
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
