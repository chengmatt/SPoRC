# Plot biological inputs across models

Plots movement, natural mortality, spawning weight-at-age and
maturity-at-age in the terminal year across one or more SPoRC models.

## Usage

``` r
get_biological_plot(data, rep, model_names)
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`),
  used for `WAA`, `MatAA`, `ages`, `n_pop` and `do_recruits_move`.

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`), used for
  `Movement` and `natmort`.

- model_names:

  Character vector of length `n_models` with a name for each model, used
  in the legend.

## Value

An unnamed list of four elements:

1.  A list of `n_pop` movement plots (one per population), faceted by
    the region moved to, and by the region moved from and season. The
    first age is left out when `do_recruits_move = 0`

2.  Natural mortality at age

3.  Spawning weight-at-age

4.  Maturity-at-age

Plots 2 to 4 are faceted by region, and by sex and season, with one line
type per population.

## See also

Other Plotting:
[`get_at_age_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md),
[`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md),
[`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md),
[`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
[`plot_all_basic()`](https://chengmatt.github.io/SPoRC/dev/reference/plot_all_basic.md),
[`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  plots <- get_biological_plot(
    data        = list(data1, data2),
    rep         = list(rep1, rep2),
    model_names = c("Base", "Sensitivity")
  )

  plots[[1]][[1]]  # movement plot for population 1
  plots[[1]][[2]]  # movement plot for population 2, etc
  plots[[2]]       # natural mortality
  plots[[3]]       # weight-at-age
  plots[[4]]       # maturity-at-age
} # }
```
