# Truncate an array's year dimension

Helper function that keeps the first `n_years` of one dimension, however
many dimensions the array has.

## Usage

``` r
truncate_years(arr, n_years, yr_dim = 3)
```

## Arguments

- arr:

  Array to truncate, or `NULL`.

- n_years:

  Number of years to keep.

- yr_dim:

  Position of the year dimension (default = `3`).

## Value

`arr` with its years truncated.
