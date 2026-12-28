# Build a bin selection array for each fleet

Helper function that turns a per-fleet selection of bins into the
`[n_bins x n_fleets]` array of 0/1 weights read by the objective. It is
used for the ages in an index (`fish_idx_ages`, `srv_idx_ages`), and for
the bins a composition is fit over (the `*_bins` arguments).

## Usage

``` r
parse_bin_subset(idx_bins, n_bins, n_fleets, what)
```

## Arguments

- idx_bins:

  List with one element per fleet (bin indices, or `NULL` for all bins),
  an array `[n_bins x n_fleets]`, or `NULL` for all bins.

- n_bins:

  Number of bins, model ages for an index and observed bins for a
  composition.

- n_fleets:

  Number of fleets.

- what:

  Name used in error messages.

## Value

Array `[n_bins x n_fleets]` of 0/1 weights.
