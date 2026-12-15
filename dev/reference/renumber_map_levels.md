# Renumber map levels to run from one with no gaps

Fixing cells of a shared map leaves gaps in the level numbers, which
`factor` would keep as unused levels.

## Usage

``` r
renumber_map_levels(x)
```

## Arguments

- x:

  Integer array of map levels and `NA`.

## Value

The same array with its levels renumbered.
