# Scaled beta prior on steepness

Called once from the "Steepness (Prior)" section of `SPoRC_rtmb.R`.

## Usage

``` r
get_steepness_prior(h_prior, h_trans, prior_jacobian = 0, jacobian_rows = NULL)
```

## Arguments

- h_prior:

  Data frame with optional columns `lb` and `ub` giving the beta's
  support (defaulting to `0.2` and `1`), and columns `pop`, `region`,
  `mu` (prior mean steepness, natural scale), `sd` (prior SD, natural
  scale) with one row per penalized parameter.

- h_trans:

  Array `[pop, region]` of steepness on its transformed (0.2, 1) scale.

- prior_jacobian:

  Integer. `1` adds the log-Jacobian of the scaled logit steepness is
  estimated through, see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
  `0` (default) adds nothing.

- jacobian_rows:

  A `0` or `1` for each row, from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md),
  so the Jacobian is added once for each estimated parameter. `NULL`
  (default) adds it on every row.

## Value

Numeric scalar negative log-likelihood contribution, summed across all
rows of `h_prior`.
