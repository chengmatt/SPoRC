# Work out dsem total effects from the path coefficients

Helper function used by
[`dsem_total_effect`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md).
Steps forward one lag at a time, so the matrices stay at the number of
series whatever the number of lags.

## Usage

``` r
get_dsem_total_effect(
  dsem_beta,
  ln_dsem_sd,
  dsem_model,
  n_lags,
  type,
  beta_cov = NULL
)
```

## Arguments

- dsem_beta:

  Estimated path and covariance coefficients.

- ln_dsem_sd:

  Estimated sds, log scale.

- dsem_model:

  Output of
  [`read_dsem_arrows`](https://chengmatt.github.io/SPoRC/dev/reference/read_dsem_arrows.md).

- n_lags:

  Number of years to follow the change for.

- type:

  `"pulse"` or `"press"`.

- beta_cov:

  Covariance matrix of `dsem_beta` (default = `NULL`, no standard
  errors).

## Value

Data frame described in
[`dsem_total_effect`](https://chengmatt.github.io/SPoRC/dev/reference/dsem_total_effect.md).
