# Get the length labels of the observed length bins

Helper function that labels each observed length bin by the first model
length bin mapped into it, so without `LenBinMap` the labels are the
model lengths.

## Usage

``` r
obs_len_labels(data)
```

## Arguments

- data:

  List of data.

## Value

Numeric vector with one label per observed length bin.
