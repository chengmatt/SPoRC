# Beta prior on tag reporting rates

Beta prior on the fishery tag reporting rates, either symmetric
(`type = 0`) or with a given mean and sd (`type = 1`).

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

  Data frame with columns `region`, `block`, `fleet`, `type`, `mu` and
  `sd`, one row per parameter. Options for `type`:

  - `0`: Symmetric beta on (0, 1), with `sd` as its concentration (see
    [`dbeta_symmetric`](https://chengmatt.github.io/SPoRC/dev/reference/dbeta_symmetric.md))

  - `1`: Beta with mean `mu` and standard deviation `sd`

- conv_tag_fish_reporting_pars:

  Tag reporting rates `[n_regions x n_blocks x n_fish_fleets]`, logit
  scale.

- prior_jacobian:

  Whether to add the log Jacobian of the logit to each row (default =
  `0`), see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

- jacobian_rows:

  Whether each row adds the Jacobian (`0` or `1`), from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md),
  so it is added once per estimated parameter (default = `NULL`, every
  row).

## Value

Negative log likelihood, summed over the rows of
`conv_tag_fishrep_prior`.
