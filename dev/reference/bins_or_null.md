# Get a bin selection array, or NULL when every bin is fit

Helper function used by both the objective and
[`get_osa`](https://chengmatt.github.io/SPoRC/dev/reference/get_osa.md),
so the two agree on which bins are fit. `NULL` means every bin is fit,
so the restriction is skipped.

## Usage

``` r
bins_or_null(x)
```

## Arguments

- x:

  Bin selection array `[n_obs_bins x n_fleets]` of 0/1 weights, or
  `NULL`.

## Value

`x`, or `NULL` when it is missing or selects every bin.
