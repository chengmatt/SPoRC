# Process error log likelihood of movement deviations

Log likelihood of `move_devs` (see
[`do_move_re_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_move_re_mapping.md)).
Each process error block of origin-destination pairs is one separable
normal density over population, year, season, age and sex, with an AR(1)
(`"ar1"`), an unstructured correlation (`"us"`) or independence along
each dimension. The sd in `PE_pars` is the conditional sd (as
`ln_sigmaNAA` is for the state). With no correlation, each cell is
penalized on its own, and cells that are `NA` in `map_move_devs` are
skipped (this is how a dsem takes over a single series). With a
correlation, a block is skipped when all its cells are `NA`, and an
error is given when only some are. Returns zero when the dsem has the
density (`move_dsem = 1`) or no deviations are estimated.

## Usage

``` r
Get_move_PE_loglik(
  move_year_re,
  move_age_re,
  move_pop_re,
  move_seas_re,
  move_sex_re,
  PE_pars,
  move_pop_corr_pars,
  move_seas_corr_pars,
  move_sex_corr_pars,
  move_devs,
  map_move_devs,
  move_pairs,
  move_pe_block,
  move_pop_block,
  move_year_block,
  move_seas_block,
  move_age_block,
  move_sex_block,
  move_dsem
)
```

## Arguments

- move_year_re:

  Structure over years: `0` none, `1` iid, `2` AR(1).

- move_age_re:

  Structure over ages: `0` none, `1` iid, `2` AR(1).

- move_pop_re:

  Structure over populations: `0` none, `1` iid or blocks, `2`
  unstructured.

- move_seas_re:

  Structure over seasons, with the same options as `move_pop_re`.

- move_sex_re:

  Structure over sexes, with the same options as `move_pop_re`.

- PE_pars:

  Log conditional sd, age correlation and year correlation
  (unconstrained) `[n_regions x n_regions_to x 3]`, shared within each
  process error block.

- move_pop_corr_pars:

  Unconstrained parameters of the unstructured correlation over
  populations.

- move_seas_corr_pars:

  Unconstrained parameters of the unstructured correlation over seasons.

- move_sex_corr_pars:

  Unconstrained parameters of the unstructured correlation over sexes.

- move_devs:

  Movement deviations
  `[n_pop x n_regions x n_regions_to x n_years x n_seas x n_ages x n_sexes]`.

- map_move_devs:

  Map of the deviations, `NA` where a cell is fixed or the dsem has it.

- move_pairs:

  Origin and destination of each pair, one row per pair.

- move_pe_block:

  Process error block of each pair.

- move_pop_block, move_year_block, move_seas_block, move_age_block,
  move_sex_block:

  Block of each level of that dimension, `NA` where inactive.

- move_dsem:

  Whether the dsem has the density (`0` or `1`).

## Value

Log likelihood (positive scale).
