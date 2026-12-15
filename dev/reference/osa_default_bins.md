# Get default bin labels for internal OSA residuals

Helper function that fills in `bins` and `bin_label` from the data when
they are not supplied to
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md).
Uses the model ages (or length bins) when the observations have all of
them, and the observed bin index otherwise (e.g., when ageing error
gives fewer observed ages than model ages).

## Usage

``` r
osa_default_bins(data, comp_source, pop = FALSE, discard = FALSE)
```

## Arguments

- data:

  Data list from the fitted model.

- comp_source:

  Composition data source, as in
  [`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md).

- pop:

  Whether the data source is population-specific (default = `FALSE`).

- discard:

  Whether the data source is discards (default = `FALSE`).

## Value

List with `bins` and `bin_label` (`"Age"` or `"Length"`).
