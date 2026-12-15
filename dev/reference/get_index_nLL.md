# Negative log likelihood of an index

Evaluates a lognormal, normal or multivariate normal index likelihood.

## Usage

``` r
get_index_nLL(
  obs,
  pred,
  sigma,
  like_type,
  Sigma = NULL,
  const = 0,
  bias_correct_oe = 0
)
```

## Arguments

- obs:

  Observed index values.

- pred:

  Predicted index values.

- sigma:

  Standard deviations, log scale for the lognormal and arithmetic scale
  for the normal. Ignored when `like_type = 2`.

- like_type:

  Index likelihood. Options:

  - `0`: Lognormal

  - `1`: Normal

  - `2`: Multivariate normal with a fixed covariance `Sigma`, for a
    survey that provides a covariance across years

- Sigma:

  Covariance matrix (default = `NULL`). Required when `like_type = 2`,
  and must be symmetric and positive definite (checked during setup).

- const:

  Constant added inside the logarithms of the lognormal (default = `0`).

- bias_correct_oe:

  Whether to bias-correct the lognormal by subtracting \\\sigma^2 / 2\\
  from the log prediction (default = `0`).

## Value

Negative log likelihood of each observation, the same length as `obs`.
For the multivariate normal, the total is in the first element and the
rest are zero.
