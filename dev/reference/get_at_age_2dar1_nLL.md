# Negative log likelihood of at-age observations correlated over age and year

Evaluates a separable AR(1) across ages and AR(1) across years (the
covariance is the Kronecker product of the two) on a complete block of
standardized residuals.

## Usage

``` r
get_at_age_2dar1_nLL(resid, sigma, trans_rho_age, trans_rho_year)
```

## Arguments

- resid:

  Residuals `[year x age]`.

- sigma:

  Standard deviations, the same dimensions as `resid`.

- trans_rho_age:

  Correlation between neighboring ages, unconstrained (back-transformed
  with
  [`rho_trans`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md)).

- trans_rho_year:

  Correlation between neighboring years, unconstrained (back-transformed
  with
  [`rho_trans`](https://chengmatt.github.io/SPoRC/dev/reference/rho_trans.md)).

## Value

Negative log likelihood of the block (scalar).
