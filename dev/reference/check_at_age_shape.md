# Check the dimensions of an at-age array

Gives an error when an at-age array (for example, one missing the sex
dimension) does not have the expected dimensions.

## Usage

``` r
check_at_age_shape(x, expected_dims, what)
```

## Arguments

- x:

  The array, or `NULL` to skip the check.

- expected_dims:

  Expected dimensions.

- what:

  Name used in the message.

## Value

`invisible(NULL)`. Called for its error.
