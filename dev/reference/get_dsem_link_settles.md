# Find which linked series settle on one variance

Helper function used for the initial age deviations, which need a single
spread. A series is only read through its marginal variance when that
variance settles, where a moderated sd or a self path with a lag of one
or more never settles, and those series use `ln_sigmaR` instead.

## Usage

``` r
get_dsem_link_settles(dsem_model, link_col, sd_arrow)
```

## Arguments

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- link_col:

  Grid column of each linked series.

- sd_arrow:

  Arrow row of each series' own sd line, `0` when moderated.

## Value

Integer vector, `1` where the series settles.
