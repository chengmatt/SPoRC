# Scaled beta prior on steepness

Beta prior on steepness rescaled to `[lb, ub]` (`[0.2, 1]` by default),
with shape parameters from
[`get_beta_scaled_pars`](https://chengmatt.github.io/SPoRC/dev/reference/get_beta_scaled_pars.md).

## Usage

``` r
get_steepness_prior(h_prior, h_trans, prior_jacobian = 0, jacobian_rows = NULL)
```

## Arguments

- h_prior:

  Data frame with columns `pop`, `region`, `mu` (prior mean, natural
  scale) and `sd` (prior sd, natural scale), one row per parameter, and
  optional columns `lb` and `ub` for the bounds of the beta (`0.2` and
  `1` when not given).

- h_trans:

  Steepness `[n_pop x n_regions]`, on its (0.2, 1) scale.

- prior_jacobian:

  Whether to add the log Jacobian of the scaled logit that steepness is
  estimated on (default = `0`), see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

- jacobian_rows:

  Whether each row adds the Jacobian (`0` or `1`), from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md),
  so it is added once per estimated parameter (default = `NULL`, every
  row).

## Value

Negative log likelihood, summed over the rows of `h_prior`.
