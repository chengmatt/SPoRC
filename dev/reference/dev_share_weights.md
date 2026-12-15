# Penalty weights for a mapped deviation array

Cells with the same map level are one parameter, so each takes one over
the number of cells at its level (a fixed cell takes zero), and the
parameter is penalized once.

## Usage

``` r
dev_share_weights(map, dims)
```

## Arguments

- map:

  Map levels, `NA` where a cell is fixed, or `NULL` when every cell is
  its own parameter.

- dims:

  Dimensions of the returned weights.

## Value

An array of weights with dimensions `dims`, all ones when `map` is
`NULL`.
