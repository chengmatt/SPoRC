# Build a parameter map that shares over some dimensions

Gives one parameter to each combination of the dimensions not in
`share_over`, so cells that differ only along `share_over` share a
parameter. This is used by the `"est_shared_<dims>"` options across the
setup functions.

## Usage

``` r
build_pe_map(dims, share_over = character(0))
```

## Arguments

- dims:

  Named integer vector of array dimensions, e.g.,
  `c(region = 3, season = 4, fleet = 2)`.

- share_over:

  Names of the dimensions shared across (default = `character(0)`, one
  parameter per cell).

## Value

Integer array with dimensions `dims`, numbering the parameters from 1.
