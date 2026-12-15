# Check that a bin restriction leaves at least two bins

Helper function that stops setup when a fleet's compositions would be
fit over fewer than two bins, since a composition with one bin has no
information and the one-step-ahead residuals fail on it. Fleets that are
not fit are skipped.

## Usage

``` r
check_comp_bins_min(bins_arr, like_vals, what)
```

## Arguments

- bins_arr:

  Bin selection array `[n_obs_bins x n_fleets]` from
  [`parse_comp_bins`](https://chengmatt.github.io/SPoRC/dev/reference/parse_comp_bins.md).

- like_vals:

  Likelihood code of each fleet, where `999` is not fit, or `NULL` to
  check every fleet.

- what:

  Name of the bins argument, used in the error.

## Value

`bins_arr`, invisibly.
