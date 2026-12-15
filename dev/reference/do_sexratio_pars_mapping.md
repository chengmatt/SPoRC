# Map sex ratio parameters

Builds the map for `sexratio_pars`
`[n_pop x n_regions x n_sexratio_blocks]`, the proportion of recruits
that are female, on the logit scale.

## Usage

``` r
do_sexratio_pars_mapping(input_list, sexratio_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sexratio_spec:

  How `sexratio_pars` is estimated. Options:

  - `"est_all"`: By population, region and block. Not allowed when
    `rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`

  - `"est_shared_r"`: By population and block, shared across regions

  - `"est_shared_pop_r"`: By block, shared across populations and
    regions (requires the same blocks for every population and region)

  - `"fix"`: All values fixed (required when `n_sexes = 1`)

## Value

Updated `input_list` with `$map$sexratio_pars`.
