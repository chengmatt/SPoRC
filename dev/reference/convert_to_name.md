# Convert integer codes to option names

Lets an option that is checked by name also take its integer code.
Anything that is not a number is returned as given. A code shared by two
names, such as `1` for `"iid"` and `"dsem"`, returns the first name.

## Usage

``` r
convert_to_name(x, lookup, option_name)
```

## Arguments

- x:

  Option value: names, integer codes, or `NULL`.

- lookup:

  Named vector or list of codes, e.g.
  `c(none = 0, vb_schnute = 1, richards = 2)`.

- option_name:

  Character. Option name used in the error message.

## Value

`x` as option names, keeping its names and dims.
