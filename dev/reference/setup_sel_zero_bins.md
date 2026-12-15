# Flag the bins a fleet does not select

Helper function that turns the bins each fleet does not select into a
0/1 matrix.

## Usage

``` r
setup_sel_zero_bins(x, n_fleets, n_bins, what)
```

## Arguments

- x:

  List with one element per fleet (bins with zero selectivity, or `NULL`
  for none), or `NULL`.

- n_fleets:

  Number of fleets.

- n_bins:

  Number of selectivity bins.

- what:

  Argument name used in messages.

## Value

Matrix `[n_bins x n_fleets]` of 0/1 flags, or `NULL` when `x` is `NULL`.
