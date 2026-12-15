# Plot all basic quantities to a PDF

Runs
[`get_biological_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md),
[`get_data_fitted_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md),
[`get_ts_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
[`get_selex_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md)
and
[`get_nLL_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_nLL_plot.md)
with their defaults, and writes every plot to a single PDF
(`plot_results.pdf`, 25 by 13 inches per page).

## Usage

``` r
plot_all_basic(data, rep, sd_rep, model_names, out_path)
```

## Arguments

- data:

  List of length `n_models` of SPoRC data lists (`input_list$data`).

- rep:

  List of length `n_models` of SPoRC report lists (`obj$rep`).

- sd_rep:

  List of length `n_models` of SPoRC sdreport objects
  (`RTMB::sdreport(obj)`), used for the confidence intervals in
  [`get_ts_plot`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md).

- model_names:

  Character vector of length `n_models` with a name for each model, used
  in the legends and facets.

- out_path:

  Folder that `plot_results.pdf` is written to (required).

## Value

Called for its side effect of writing `plot_results.pdf` to `out_path`.

## See also

Other Plotting:
[`get_at_age_fits_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_at_age_fits_plot.md),
[`get_biological_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_biological_plot.md),
[`get_data_fitted_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_data_fitted_plot.md),
[`get_selex_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_plot.md),
[`get_ts_plot()`](https://chengmatt.github.io/SPoRC/dev/reference/get_ts_plot.md),
[`theme_sablefish()`](https://chengmatt.github.io/SPoRC/dev/reference/theme_sablefish.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  plot_all_basic(
    data        = list(data1, data2),
    rep         = list(rep1, rep2),
    sd_rep      = list(sd_rep1, sd_rep2),
    model_names = c("Base", "Sensitivity"),
    out_path    = here::here()
  )
} # }
```
