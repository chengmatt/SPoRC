# Draw an observed index under its likelihood

Draws an observed index under the same likelihood the estimation model
uses for it, so a self-test of a normal or multivariate normal index is
not simulated with lognormal error.

## Usage

``` r
draw_index_obs(
  true,
  se,
  like_type = 0,
  d = NULL,
  lambda = NULL,
  u = NULL,
  bias_correct_oe = 0
)
```

## Arguments

- true:

  True index values.

- se:

  Observation error sd, on the log scale for lognormal and the
  arithmetic scale for normal. Not used for multivariate normal, which
  takes its scale from the covariance.

- like_type:

  Likelihood code: `0` lognormal, `1` normal, `2` multivariate normal
  (default = `0`).

- d:

  Common-factor sd for this observation, from
  [`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md)
  (default = `NULL`). Required under multivariate normal.

- lambda:

  Common-factor loading for this observation, from
  [`cov_to_factor`](https://chengmatt.github.io/SPoRC/dev/reference/cov_to_factor.md)
  (default = `NULL`). Required under multivariate normal.

- u:

  Shared factor draw for this fleet and replicate, constant across years
  (default = `NULL`). Required under multivariate normal.

- bias_correct_oe:

  Whether a lognormal observation is drawn at its mean (`1`) or median
  (`0`) (default = `0`).

## Value

Observed index values, the same length as `true`.
