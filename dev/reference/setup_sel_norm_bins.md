# Set up the bins selectivity is standardized over

Helper function that records which bins the mean-one standardization of
selectivity averages over for each fleet. Every bin is the default,
while a fleet whose catchability is defined against part of the bin
range is standardized over that part.

## Usage

``` r
setup_sel_norm_bins(input_list, sel_norm_bins, prefix, n_fleets, bins)
```

## Arguments

- input_list:

  Input list with `$data`.

- sel_norm_bins:

  List with one element per fleet (bin indices, or `NULL` for all bins),
  or `NULL` for all bins.

- prefix:

  Selectivity type, `"fish"`, `"ret"` or `"srv"`.

- n_fleets:

  Number of fleets.

- bins:

  Number of bins.

## Value

Updated `input_list` with `$data$<prefix>_sel_norm_bins`.
