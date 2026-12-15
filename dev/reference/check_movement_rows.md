# Check that every row of a movement array sums to one

Each row gives where the fish in one region move to, so a row that does
not sum to one would add or remove fish.

## Usage

``` r
check_movement_rows(x, arg_name)
```

## Arguments

- x:

  Movement array, with the region fish move from in the second dimension
  and the region they move to in the third.

- arg_name:

  Name of the argument `x` was given as, used in the error message.

## Value

No return value. Stops when a row is more than `1e-6` from one.
