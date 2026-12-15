# Plot the data fitted to across models

Plots which data sources were fitted to in each year, region and model,
with one point for each year where a source is used (its `Use*`
indicator equals 1). This can be used to check data availability and
compare data structures across models.

## Usage

``` r
get_data_fitted_plot(data, model_names)
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`). The
  following indicators are read:

  - `UseCatch`, `UseFishIdx`, `UseSrvIdx`, `UseFishAgeComps`,
    `UseFishLenComps`, `UseSrvAgeComps` and `UseSrvLenComps`
    `[n_regions x n_years x n_seas x n_fleets]`

  - Their population-specific forms (`UseFishIdx_pop`,
    `UseFishAgeComps_pop`, etc.), included when any element equals 1

  - `conv_tag_release_indicator`, included when `use_conv_fish_tagging`
    has any 1s

- model_names:

  Character vector of length `n_models` with a name for each model, used
  for the row facets.

## Value

A `ggplot` object with year on the x-axis and data source (by
population, season and fleet) on the y-axis, faceted by model and
region.

## See also

Other Plotting:
[`get_at_age_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md),
[`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md),
[`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md),
[`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
[`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md),
[`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  get_data_fitted_plot(
    data        = list(data1, data2),
    model_names = c("Base", "Sensitivity")
  )
} # }
```
