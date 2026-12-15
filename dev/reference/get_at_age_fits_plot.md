# Plot at-age observation fits across models

Plots observed at-age data (points with 95% intervals) against the
predicted values of one or more SPoRC models (lines colored by model),
faceted by age, and by fleet, region and sex. Intervals use the standard
deviation each fleet was fit with, and are lognormal or normal following
the fleet's likelihood.

## Usage

``` r
get_at_age_fits_plot(data, rep, model_names, data_source = "CatchAA")
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`),
  used for the at-age observations and their `Use*` indicators.

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`), used for
  the predicted at-age values and their standard deviations.

- model_names:

  Character vector of length `n_models` with a name for each model, used
  in the legend.

- data_source:

  At-age data source to plot (default = `"CatchAA"`). Options:

  - `"CatchAA"`: Retained catch at age

  - `"DiscardAA"`: Discards at age

  - `"SrvIdxAA"`: Survey index at age

## Value

A `ggplot` object, or `NULL` when no model fits that data source.

## See also

Other Plotting:
[`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md),
[`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md),
[`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md),
[`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
[`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md),
[`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)
