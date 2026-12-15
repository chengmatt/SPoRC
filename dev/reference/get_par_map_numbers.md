# Parameter number of each value of a parameter array

Parameter number of each value of a parameter array

## Usage

``` r
get_par_map_numbers(par_array, par_map)
```

## Arguments

- par_array:

  Parameter array.

- par_map:

  Its map, or `NULL` when every value is estimated separately.

## Value

Array with the dimensions of `par_array`, `NA` where a value is fixed.
`NULL` when `par_array` is `NULL`.
