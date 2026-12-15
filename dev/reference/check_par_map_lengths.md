# Check every parameter against the length of its map

Helper function that stops setup when a parameter and its map differ in
length, which is usually a starting value given at the wrong shape. A
map with no parameter of that name is also reported.

## Usage

``` r
check_par_map_lengths(parameters, mapping)
```

## Arguments

- parameters:

  Parameter list.

- mapping:

  Map list.

## Value

`invisible(NULL)`.
