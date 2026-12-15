# Set starting values for the double normal peak

Helper function that starts the peak of every double normal fleet in the
middle of the bin range, since a peak left at zero gives a `NaN` curve
when the first bin is zero. Under a par sex offset, the sexes after the
first hold offsets and stay at zero.

## Usage

``` r
seed_dbnrml_peak(pars, sel_model_arr, bin_vec, sex_offset = NULL)
```

## Arguments

- pars:

  Selectivity parameters
  `[n_regions x n_pars x n_blocks x n_sexes x n_fleets]`.

- sel_model_arr:

  Selectivity forms `[n_regions x n_years x n_fleets]`.

- bin_vec:

  Bins selectivity is evaluated over.

- sex_offset:

  Sex offset of each fleet (default = `NULL`).

## Value

Updated `pars`.
