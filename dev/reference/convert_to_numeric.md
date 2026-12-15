# Convert option names to integer codes

Helper function that converts option names to their integer codes
through a named lookup, while numeric input is returned as given. Arrays
keep their dimensions, and a name not in the lookup stops with the valid
options.

## Usage

``` r
convert_to_numeric(x, lookup)
```

## Arguments

- x:

  Option names or codes, as a vector or array.

- lookup:

  Named list or vector of codes, such as
  `list(none = 999, Multinomial = 0)`.

## Value

Numeric vector or array with the same shape as `x`, without names.
