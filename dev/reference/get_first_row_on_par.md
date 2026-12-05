# First prior row on each estimated parameter

First prior row on each estimated parameter

## Usage

``` r
get_first_row_on_par(row_par_num)
```

## Arguments

- row_par_num:

  Parameter number each row reads, `NA` where the map fixes it. For
  Dirichlet rows, a list with the logits' parameter numbers for each
  row.

## Value

`1` for the first row on each estimated parameter, or set of parameters,
and `0` for every other row.
