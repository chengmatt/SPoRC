# Parameter number of every value of a parameter array, read from its map

Parameter number of every value of a parameter array, read from its map

## Usage

``` r
get_par_map_numbers(par_array, par_map)
```

## Arguments

- par_array:

  Parameter array.

- par_map:

  Its factor map, `NULL` when every value is its own parameter.

## Value

An array the shape of `par_array`, `NA` where the map fixes a value.
`NULL` when `par_array` is.
