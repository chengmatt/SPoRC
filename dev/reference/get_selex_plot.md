# Plot fishery and survey selectivity across models

Plots age- or length-based selectivity for all fishery and survey fleets
across one or more SPoRC models. When several years are plotted, curves
are colored by year, so that time-varying selectivity can be compared
across models.

## Usage

``` r
get_selex_plot(rep, model_names, Selex_Type = "age", year_indx = NULL)
```

## Arguments

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`).

- model_names:

  Character vector of length `n_models` with a name for each model, used
  for the linetype legend.

- Selex_Type:

  Whether to plot age- or length-based selectivity (default = `"age"`).
  Options:

  - `"age"`: Age-based selectivity (`fish_sel`, `srv_sel`), faceted by
    population and sex, and by region, fleet and season

  - `"length"`: Length-based selectivity (`fish_sel_l`, `srv_sel_l`),
    faceted by sex, and by region and fleet. Requires a model with
    length-based selectivity

- year_indx:

  Year index, or vector of year indices, to plot (default = `NULL`, the
  terminal year).

## Value

An unnamed list of two `ggplot` objects: fishery selectivity, then
survey selectivity.

## See also

Other Plotting:
[`get_at_age_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md),
[`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md),
[`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md),
[`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
[`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md),
[`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  # Terminal year only
  plots <- get_selex_plot(list(rep1, rep2), c("Base", "Sensitivity"))

  # All years to visualize time-varying selectivity
  plots <- get_selex_plot(list(rep1), "Base", Selex_Type = "age", year_indx = 1:40)

  plots[[1]] # fishery selectivity
  plots[[2]] # survey selectivity
} # }
```
