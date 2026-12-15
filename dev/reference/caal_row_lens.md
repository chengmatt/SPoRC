# Get the length labels of the conditional age-at-length rows

Helper function that labels each row by the first model length bin it
covers, so without `CAAL_LenBinMap` the labels are the model lengths.

## Usage

``` r
caal_row_lens(data)
```

## Arguments

- data:

  List of data.

## Value

Numeric vector with one label per age-at-length row.
