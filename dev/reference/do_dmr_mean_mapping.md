# Map mean discard mortality parameters

Builds the map for `logit_dmr_mean`
`[n_regions x n_seas x n_fish_fleets]`, the mean discard mortality rate
on the logit scale.

## Usage

``` r
do_dmr_mean_mapping(input_list, dmr_mean_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- dmr_mean_spec:

  How `logit_dmr_mean` is estimated, with the same options as
  `sigmaF_spec` in
  [`do_sigmaF_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sigmaF_mapping.md).

## Value

Updated `input_list` with `$map$logit_dmr_mean`.
