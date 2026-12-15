# Check that a fleet setting has one entry per fleet

Gives an error when a setting read fleet by fleet has the wrong length,
rather than letting it be read as `NA` later.

## Usage

``` r
check_fleet_spec_length(spec, n_fleets, what, allow_null = FALSE)
```

## Arguments

- spec:

  The setting.

- n_fleets:

  Number of fleets.

- what:

  Argument name, used in the message.

- allow_null:

  Whether `NULL` is allowed (default = `FALSE`).

## Value

`invisible(NULL)`. Called for its error.
