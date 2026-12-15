# Find the sd line of each linked series

Helper function that finds the sd line of each linked series (the
two-headed arrow from it to itself at lag zero). Under
`RecDevs_model = "dsem"` that value stands in for `sigmaR`, while a
moderated sd changes by year and cannot, so that series gets a `0`.

## Usage

``` r
get_dsem_link_sd_arrow(dsem_model, link_col)
```

## Arguments

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- link_col:

  Grid column of each linked series.

## Value

Integer vector with the arrow row of each linked series' sd line, `0`
where there is none.
