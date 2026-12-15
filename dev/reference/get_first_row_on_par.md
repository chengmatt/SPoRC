# First prior row on each estimated parameter

First prior row on each estimated parameter

## Usage

``` r
get_first_row_on_par(row_par_num)
```

## Arguments

- row_par_num:

  Parameter number of each prior row, `NA` where it is fixed. For
  Dirichlet priors, a list of the parameter numbers in each row.

## Value

`1` for the first row on each estimated parameter (or set of parameters)
and `0` for the other rows.
