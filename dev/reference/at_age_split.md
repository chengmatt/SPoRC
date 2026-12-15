# Decode an at-age aggregation type into the dimensions it splits

The codes follow the composition types: `"agg"` (`0`) sums over regions
and sexes, `"spltRaggS"` (`1`) keeps regions apart and sums over sexes,
`"aggRspltS"` (`2`) sums over regions and keeps sexes apart, and
`"spltRspltS"` (`3`) keeps both apart.

## Usage

``` r
at_age_split(code)
```

## Arguments

- code:

  Aggregation type, `0` to `3`.

## Value

A list with logical `region` and `sex`, `TRUE` where that dimension is
split.
