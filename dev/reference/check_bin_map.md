# Check a map from model bins to observed bins

Helper function used for `AgeingError` and `LenBinMap`, each an
`[n_model_bins x n_obs_bins]` matrix the expected composition is
multiplied through to land on the observed bins. Each row is one model
bin's share across the observed bins and sums to one, while a row of
zeros drops that model bin (such as a shifted identity,
`diag(1, 10)[, 2:10]`). A column of zeros or a negative entry stops
setup.

## Usage

``` r
check_bin_map(x, n_model_bins, what, strict = TRUE, tol = 1e-08)
```

## Arguments

- x:

  Matrix to check.

- n_model_bins:

  Number of model bins, the required number of rows.

- what:

  Argument name used in messages.

- strict:

  Whether a row sum outside `tol` stops setup (`TRUE`) or is reported in
  the setup messages (`FALSE`) (default = `TRUE`).

- tol:

  How far a row sum may be from one (default = `1e-8`). `AgeingError`
  uses `0.05`, since published matrices are rounded.

## Value

`x` as a matrix, invisibly.
