# Find whether a dsem series, or one that it depends on, is a random walk

A random walk is a self path with a lag of one that is fixed at one.

## Usage

``` r
has_dsem_walk(dsem_model, series)
```

## Arguments

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- series:

  Grid column of the series.

## Value

`TRUE` or `FALSE`.
