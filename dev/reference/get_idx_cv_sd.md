# Index sd for a multivariate normal fleet with a coefficient of variation

Index sd for a multivariate normal fleet with a coefficient of variation

## Usage

``` r
get_idx_cv_sd(mvn, r, y, seas, idx_cv, idx)
```

## Arguments

- mvn:

  One fleet's element from
  [`build_idx_factor`](https://chengmatt.github.io/SPoRC/dev/reference/build_idx_factor.md),
  or `NULL` for a fleet without a covariance.

- r, y, seas:

  Region, year and season indices.

- idx_cv:

  Coefficient of variation.

- idx:

  Index value the coefficient of variation is multiplied by.

## Value

The covariance's sd for a cell it covers, and `idx_cv * idx` otherwise.
