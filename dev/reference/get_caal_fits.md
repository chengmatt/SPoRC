# Get conditional age-at-length fits as mean age within each length bin

Summarizes the conditional age-at-length fits as the observed and
predicted mean age within each length bin, which can be plotted over
years or against length. Note that mean ages are computed over age bin
indices (1, 2, ...), not the age labels. One-step-ahead residuals for
these data can be computed with
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md)
(`comp_source = "Fish_caal"` or `"Srv_caal"`) and plotted with
[`plot_resids`](https://chengmatt.github.io/SPoRC/dev/reference/plot_resids.md).

## Usage

``` r
get_caal_fits(data, rep)
```

## Arguments

- data:

  Data list from the fitted model.

- rep:

  Report list from the fitted model.

## Value

A data frame with one row per region, year, season, length bin, sex and
fleet with aged fish, and columns `Region`, `Year`, `Season`, `Len_Bin`,
`Length` (first model length bin of the row), `Sex`, `Fleet`, `Type`
(`"Fishery"` or `"Survey"`), `obs` and `pred` (mean age), `sd_pred`
(predicted standard deviation of age within the bin) and `ISS` (number
aged). Empty when the model has no conditional age-at-length data.

## See also

Other Model Diagnostics:
[`do_jitter()`](https://chengmatt.github.io/SPoRC/dev/reference/do_jitter.md),
[`do_likelihood_profile()`](https://chengmatt.github.io/SPoRC/dev/reference/do_likelihood_profile.md),
[`do_retrospective()`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md),
[`do_runs_test()`](https://chengmatt.github.io/SPoRC/dev/reference/do_runs_test.md),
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
