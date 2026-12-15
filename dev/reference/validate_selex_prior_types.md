# Check the type column of a selectivity prior table

Helper function that checks the optional `type` column read by
[`get_selex_prior`](https://chengmatt.github.io/SPoRC/dev/reference/get_selex_prior.md),
which takes `"par"` (the default with no column), `"par_normal"` or
`"value"`. On `"value"` rows, `par` indexes the selectivity bins and
`block` must be one of the fleet's blocks.

## Usage

``` r
validate_selex_prior_types(selex_prior, use_flag, what, sel_blocks, n_bins)
```

## Arguments

- selex_prior:

  Data frame with columns `region`, `fleet`, `block`, `sex`, `par`,
  `mu`, `sd` and, optionally, `type`, or `NULL`.

- use_flag:

  Whether the prior is used, where `0` returns the table unchecked.

- what:

  Name used in error messages.

- sel_blocks:

  Selectivity blocks `[n_regions x n_years x n_fleets]`.

- n_bins:

  Number of ages or lengths the selectivity is on.

## Value

The checked table, or the input when `use_flag = 0`.
