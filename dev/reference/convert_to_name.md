# Convert integer codes to option names

Helper function that lets an option checked by name also take its
integer code. Anything that is not numeric is returned as given, and a
code shared by two names, such as `1` for `"iid"` and `"dsem"`, returns
the first name.

## Usage

``` r
convert_to_name(x, lookup, option_name)
```

## Arguments

- x:

  Option names, integer codes, or `NULL`.

- lookup:

  Named vector or list of codes, such as
  `c(none = 0, vb_schnute = 1, richards = 2)`.

- option_name:

  Option name used in the error message.

## Value

`x` as option names, keeping its names and dimensions.
