# Get one fleet's fitted bins, or NULL when every bin is fit

Helper function that makes the same decision as
[`bins_or_null`](https://chengmatt.github.io/SPoRC/dev/reference/bins_or_null.md)
for one fleet, and returns the bin numbers the likelihood subsets with.

## Usage

``` r
fleet_bins_or_null(bins_arr, f)
```

## Arguments

- bins_arr:

  Bin selection array `[n_obs_bins x n_fleets]` of 0/1 weights.

- f:

  Fleet index.

## Value

Integer vector of the bins fleet `f` is fit over, or `NULL` when every
bin is fit.
