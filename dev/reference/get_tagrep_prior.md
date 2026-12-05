# Beta prior on tag reporting rate

Called once from the "Tag Reporting Rate (Prior)" section of
`SPoRC_rtmb.R`. Supports both a symmetric-beta parameterization
(`type == 0`) and a mean/sd beta parameterization (`type == 1`).

## Usage

``` r
get_tagrep_prior(
  conv_tag_fishrep_prior,
  conv_tag_fish_reporting_pars,
  prior_jacobian = 0,
  jacobian_rows = NULL
)
```

## Arguments

- conv_tag_fishrep_prior:

  Data frame with columns `region`, `block`, `fleet`, `type` (0 =
  symmetric beta, 1 = mean/sd beta), `mu`, `sd`, one row per penalized
  parameter.

- conv_tag_fish_reporting_pars:

  Array `[region, block, fish_fleet]` of tag reporting rate parameters
  on the logit scale.

- prior_jacobian:

  Integer. `1` adds the log-Jacobian of the logit to each row of either
  type, see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).
  `0` (default) adds nothing.

- jacobian_rows:

  A `0` or `1` for each row, from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md),
  so the Jacobian is added once for each estimated parameter. `NULL`
  (default) adds it on every row.

## Value

Numeric scalar negative log-likelihood contribution, summed across all
rows of `conv_tag_fishrep_prior`.
