# Map annual recruitment deviation parameters

Builds the map for `ln_RecDevs` `[n_pop x n_regions x n_years]`, the
log-scale annual recruitment deviations. Non-natal regions are turned
off when `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`.

## Usage

``` r
do_RecDevs_mapping(input_list, RecDevs_spec, rec_dd, dont_pen_recdev_first = 0)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- RecDevs_spec:

  How `ln_RecDevs` is estimated. Options:

  - `NULL`: Estimated by population and region. Not allowed when
    `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`

  - `"est_shared_r"`: One series per population, shared across its
    regions

  - `"est_shared_pop_r"`: One series shared across populations and
    regions

  - `"fix"`: All deviations fixed at their starting values

  When `rec_dd = "global"` and `n_regions > 1`, a value other than
  `NULL` must be `"est_shared_r"` or `"est_shared_pop_r"`.

- rec_dd:

  Recruitment density dependence from
  [`Setup_Mod_Rec`](https://chengmatt.github.io/SPoRC/dev/reference/Setup_Mod_Rec.md).

- dont_pen_recdev_first:

  Number of leading years where recruitment deviations are estimated but
  not penalized (default = `0`).

## Value

Updated `input_list` with `$map$ln_RecDevs`. Starting values are set to
zero for non-natal regions under `"no_dispersal"`.

## See also

[`do_InitDevs_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_InitDevs_mapping.md),
which uses the same options.
