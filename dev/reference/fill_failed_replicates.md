# Fill failed replicates with NA

A replicate that fails to refit becomes an `NA` array shaped like one
that refit, so the results keep their replicate dimension.

## Usage

``` r
fill_failed_replicates(x)
```

## Arguments

- x:

  List with one result per replicate.

## Value

`x` with failed replicates filled.
