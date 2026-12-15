# Parse and report the bins a composition is fit over

Helper function used for every `*_bins` argument, which calls
[`parse_bin_subset`](https://chengmatt.github.io/SPoRC/dev/reference/parse_bin_subset.md)
and reports the restricted fleets in the setup messages.

## Usage

``` r
parse_comp_bins(bins, n_bins, n_fleets, what)
```

## Arguments

- bins:

  List with one element per fleet, an array, or `NULL`.

- n_bins:

  Number of observed bins, after any ageing error or length bin map.

- n_fleets:

  Number of fleets.

- what:

  Argument name used in messages and errors.

## Value

Array `[n_bins x n_fleets]` of 0/1 weights.
