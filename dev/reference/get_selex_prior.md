# Prior on selectivity parameters or values

Used for the fishery, retained and survey selectivity priors, which
share the `[n_regions x n_pars x n_blocks x n_sexes x n_fleets]` layout.
Each row of `selex_prior` is one prior, and its `type` says what the
prior is on.

## Usage

``` r
get_selex_prior(
  selex_prior,
  fixed_sel_pars,
  sel,
  sel_l,
  selex_type,
  sel_blocks,
  prior_jacobian = 0,
  jacobian_rows = NULL
)
```

## Arguments

- selex_prior:

  Data frame with columns `region`, `par`, `block`, `sex`, `fleet`,
  `mu`, `sd` and (optionally) `type`, one row per prior. Options for
  `type`:

  - `"par"` (default when there is no `type` column): Lognormal prior on
    a selectivity parameter, with `mu` on the natural scale and `sd` on
    the log scale

  - `"par_normal"`: Normal prior on the natural scale of a parameter
    estimated on the log scale (e.g., age at 50% selection), with `mu`
    and `sd` on the natural scale

  - `"value"`: Normal prior on the selectivity at one bin (given by
    `par`) in the first year of `block`, with `mu` and `sd` on the
    natural scale (e.g., keeping survey selectivity near one at a
    reference age)

- fixed_sel_pars:

  Selectivity parameters
  `[n_regions x n_pars x n_blocks x n_sexes x n_fleets]`, log scale.

- sel:

  Age-based selectivity
  `[n_pop x n_regions x n_yrs x n_seas x n_ages x n_sexes x n_fleets]`,
  read by `"value"` rows at population 1 and season 1.

- sel_l:

  Length-based selectivity
  `[n_regions x n_yrs x n_lens x n_sexes x n_fleets]`, read by `"value"`
  rows for length-based data sources.

- selex_type:

  Which selectivity `"value"` rows read: `0` for `sel` and `1` for
  `sel_l`.

- sel_blocks:

  Selectivity block of each year `[n_regions x n_yrs x n_fleets]`.

- prior_jacobian:

  Whether to add the log Jacobian of
  [`exp()`](https://rdrr.io/r/base/Log.html) to `"par_normal"` rows
  (default = `0`), see
  [`Setup_Mod_Dim`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Dim.md).

- jacobian_rows:

  Whether each row adds the Jacobian (`0` or `1`), from
  [`get_prior_jacobian_rows`](https://chengmatt.github.io/SPoRC/dev/reference/get_prior_jacobian_rows.md),
  so it is added once per estimated parameter (default = `NULL`, every
  `"par_normal"` row).

## Value

Negative log likelihood, summed over the rows of `selex_prior`.
