# Map natural mortality parameters to blocks

Builds the block index array `M_blocks` and the map for `ln_M`. Every
cell in a block shares one value of `ln_M`.

## Usage

``` r
do_natmort_mapping(
  input_list,
  M_spec,
  M_popblk_spec_vals,
  M_regionblk_spec_vals,
  M_yearblk_spec_vals,
  M_seasblk_spec_vals,
  M_ageblk_spec_vals,
  M_sexblk_spec_vals
)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- M_spec:

  Whether `ln_M` is estimated. Options: `"est_ln_M"` or `"fix"`.

- M_popblk_spec_vals:

  List of population indices in each block, e.g., `list(1, 2)`.

- M_regionblk_spec_vals:

  List of region indices in each block, e.g., `list(1:3, 4:5)`.

- M_yearblk_spec_vals:

  List of year indices in each block, e.g., `list(1:10, 11:30)`.

- M_seasblk_spec_vals:

  List of season indices in each block, e.g., `list(1, 2)`.

- M_ageblk_spec_vals:

  List of age indices in each block, e.g., `list(1:5, 6:10)`.

- M_sexblk_spec_vals:

  List of sex indices in each block, e.g., `list(1:2)` for one value or
  `list(1, 2)` for sex-specific values.

## Value

Updated `input_list` with `$map$ln_M` and `$data$M_blocks`
`[n_pop x n_regions x n_years x n_seas x n_ages x n_sexes]`.
