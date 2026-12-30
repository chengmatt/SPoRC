# Check the coefficient of variation and correlation of a multivariate normal index

Check the coefficient of variation and correlation of a multivariate
normal index

## Usage

``` r
parse_idx_cv_corr(idx_cv, idx_corr, like_type_vals, n_fleets, what)
```

## Arguments

- idx_cv:

  Coefficient of variation `[n_fleets]`, `NA` for fleets without one, or
  `NULL`.

- idx_corr:

  Correlation between observations `[n_fleets]`, or `NULL`.

- like_type_vals:

  Index likelihood codes `[n_fleets]`.

- n_fleets:

  Number of fleets.

- what:

  Index name for error messages, `"FishIdx"` or `"SrvIdx"`.

## Value

List with `cv` and `corr`, each `[n_fleets]` and `NA` for fleets without
them.
