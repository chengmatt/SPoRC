# Flag the ages a length-selective fleet does not select

Helper function that turns the ages each fleet does not select into a
0/1 matrix. Under selectivity by age the bins are ages already, so
`*_sel_zero_bins` is used there.

## Usage

``` r
setup_sel_zero_ages(x, selex_type, n_fleets, n_ages, what)
```

## Arguments

- x:

  List with one element per fleet (age indices with zero selectivity, or
  `NULL` for none), or `NULL`.

- selex_type:

  Whether selectivity is by age (`0`) or length (`1`).

- n_fleets:

  Number of fleets.

- n_ages:

  Number of model ages.

- what:

  Argument name used in messages.

## Value

Matrix `[n_ages x n_fleets]` of 0/1 flags, or `NULL` when `x` is `NULL`.
