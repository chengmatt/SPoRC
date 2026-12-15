# Plot time series across models

Plots spawning biomass, dynamic unfished spawning biomass, total
biomass, recruitment and fishing mortality time series across one or
more SPoRC models, with optional 95% confidence intervals from the
`sdreport`.

## Usage

``` r
get_ts_plot(rep, sd_rep, model_names, do_ci = TRUE)
```

## Arguments

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`).

- sd_rep:

  List of length `n_models` of SPoRC sdreport objects
  (`RTMB::sdreport(obj)`), used for the standard errors of `log_SSB`,
  `log_Dynamic_SSB0`, `log_Total_Biom` and `log_Rec`.

- model_names:

  Character vector of length `n_models` with a name for each model, used
  in the legend.

- do_ci:

  Whether to plot 95% confidence intervals (default = `TRUE`). These are
  computed on the log scale, as `exp(log(value) +/- 1.96 * se)`, and are
  not shown for fishing mortality or in plot 7.

## Value

An unnamed list of seven `ggplot` objects:

1.  All quantities, faceted by quantity and region

2.  Fishing mortality by season and fleet

3.  Recruitment

4.  Spawning biomass

5.  Total biomass

6.  Dynamic unfished spawning biomass

7.  Spawning biomass and dynamic unfished spawning biomass on the same
    panel

Each plot is faceted by region, and plots 3 to 6 by population.

## See also

Other Plotting:
[`get_at_age_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md),
[`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md),
[`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md),
[`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md),
[`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md),
[`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  plots <- get_ts_plot(
    rep        = list(rep1, rep2),
    sd_rep     = list(sdrep1, sdrep2),
    model_names = c("Base", "Sensitivity"),
    do_ci      = TRUE
  )
  plots[[4]] # SSB time series
  plots[[7]] # SSB vs dynamic B0
} # }
```
