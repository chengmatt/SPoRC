# Get the length labels of observed length bins

Helper function that labels each observed length bin, or each
conditional age-at-length row, by the first model length bin it covers.
Without a bin map the labels are the model lengths.

## Usage

``` r
len_bin_labels(data, bin_map)
```

## Arguments

- data:

  List of data.

- bin_map:

  Name of the bin map in `data`. Options: `"LenBinMap"` (observed length
  bins) or `"CAAL_LenBinMap"` (conditional age-at-length rows).

## Value

Numeric vector with one label per observed length bin or age-at-length
row.
