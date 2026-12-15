# Check the double normal start bin of each fleet

Helper function that checks the bin each fleet's double normal starts
from.

## Usage

``` r
setup_dbnrml_startbin(x, n_fleets, n_bins, what)
```

## Arguments

- x:

  Start bin of each fleet, or `NULL`.

- n_fleets:

  Number of fleets.

- n_bins:

  Number of selectivity bins.

- what:

  Argument name used in messages.

## Value

Integer vector `[n_fleets]`, all `1` for `NULL`.
