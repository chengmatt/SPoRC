# Check the raw double normal limb flags

Helper function that checks the 0/1 flags for the raw double normal
limbs.

## Usage

``` r
setup_dbnrml_raw(x, n_fleets, what)
```

## Arguments

- x:

  Flags `[n_fleets x 2]`, or `NULL`.

- n_fleets:

  Number of fleets.

- what:

  Argument name used in messages.

## Value

Integer matrix `[n_fleets x 2]`, all zero for `NULL`.
