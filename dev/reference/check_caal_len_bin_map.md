# Check the length rows of the conditional age-at-length data

Helper function that checks `CAAL_LenBinMap`, where each column is one
length row of the age-at-length data and holds a 1 for every model
length bin that row covers.

## Usage

``` r
check_caal_len_bin_map(x, n_model_bins, what)
```

## Arguments

- x:

  Matrix to check.

- n_model_bins:

  Number of model length bins, the required number of rows.

- what:

  Argument name used in messages.

## Value

`x` as a matrix.
