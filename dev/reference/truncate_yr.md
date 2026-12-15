# Truncate model inputs for one retrospective peel

Helper function used within
[`do_retrospective`](https://chengmatt.github.io/SPoRC/dev/reference/do_retrospective.md).
Removes the last `j` years from the data, parameters and mapping,
including block structures and anything else dimensioned by the number
of years.

## Usage

``` r
truncate_yr(j, data, parameters, mapping)
```

## Arguments

- j:

  Number of years to remove from the terminal year. `0` returns the full
  data.

- data:

  List of data inputs used for the RTMB model.

- parameters:

  Parameter list used for the RTMB model.

- mapping:

  List of parameter mappings used for the RTMB model.

## Value

A list of `retro_data`, `retro_parameters` and `retro_mapping`,
truncated by `j` years.
