# Build an index covariance from standard errors and one correlation

Build an index covariance from standard errors and one correlation

## Usage

``` r
build_corr_cov(idx_se, use_idx, idx_corr, f, what)
```

## Arguments

- idx_se:

  Index standard errors, arithmetic scale
  `[n_regions x n_years x n_seas]`.

- use_idx:

  Use indicators, the same dimensions.

- idx_corr:

  Correlation between any two observations.

- f:

  Fleet number, for error messages.

- what:

  Index name for error messages, `"FishIdx"` or `"SrvIdx"`.

## Value

Covariance matrix with one row per fitted observation, in the order of
`use_idx`.
