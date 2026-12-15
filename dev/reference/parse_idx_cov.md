# Check the fixed covariance matrices of a multivariate normal index

Helper function that checks each fleet's covariance matrix once at
setup. Each matrix must be square, symmetric and positive definite, with
one row per fitted observation, ordered as they appear in the fleet's
`Use` array (region varying fastest, then year, then season), since
[`RTMB::dmvnorm`](https://rdrr.io/pkg/RTMB/man/MVgauss.html) reads only
the lower triangle and gives `NaN` for a matrix that is not positive
definite.

## Usage

``` r
parse_idx_cov(cov_list, like_type_vals, use_arr, n_fleets, what)
```

## Arguments

- cov_list:

  List with one covariance matrix (or `NULL`) per fleet, or `NULL`.

- like_type_vals:

  Index likelihood code of each fleet, where only `2` (multivariate
  normal) needs a matrix.

- use_arr:

  Index indicator array `[n_regions x n_years x n_seas x n_fleets]`.

- n_fleets:

  Number of fleets.

- what:

  Name used in error messages.

## Value

List with the checked covariance matrix of each multivariate normal
fleet, and `NULL` for the other fleets.
