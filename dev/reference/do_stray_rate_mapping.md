# Map stray rate parameters

Builds the map for `stray_rate_pars` `[n_pop x max_stray_blocks]`, the
stray rates on the logit scale. All values are fixed when `n_pop = 1` or
`use_fixed_stray_rate = 1`.

## Usage

``` r
do_stray_rate_mapping(input_list, stray_rate_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- stray_rate_spec:

  How `stray_rate_pars` is estimated. Options:

  - `"fix"`: All values fixed

  - `"est_all"`: By population and block

  - `"est_shared_pop"`: By block, shared across populations (requires
    the same blocks for every population)

## Value

Updated `input_list` with `$map$stray_rate_pars`.
