# Get the map level of every cell of a deviation array

Helper function that reads the map of a deviation array as one vector,
with `NA` at a fixed cell. An array with no map entry has every cell
estimated.

## Usage

``` r
dev_map_levels(input_list, par_name)
```

## Arguments

- input_list:

  Input list with `$par` and `$map`.

- par_name:

  Name of the deviation array.

## Value

Integer vector with the map level of each cell, `NA` where fixed.
