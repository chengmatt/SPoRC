# Order dsem series within a year

Helper function that orders the series so that everything a series needs
within a year comes before it.

## Usage

``` r
peel_series_order(n_series, edge_from, edge_to)
```

## Arguments

- n_series:

  Number of series.

- edge_from:

  Series each dependency within a year comes from (the same-year paths
  and each moderated arrow's moderating series).

- edge_to:

  Series each dependency within a year points to.

## Value

List with `order`, `NULL` when the dependencies form a loop, and
`stuck`, the series left in that loop.
