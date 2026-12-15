# Map discard mortality process error (sigma_dmr) parameters

Builds the map for `ln_sigma_dmr`
`[n_regions x n_seas x n_fish_fleets]`, the log-scale standard deviation
of the discard mortality deviations (which are on the logit scale).

## Usage

``` r
do_sigma_dmr_mapping(input_list, sigma_dmr_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigma_dmr_spec:

  How `ln_sigma_dmr` is estimated, with the same options as
  `sigmaF_spec` in
  [`do_sigmaF_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sigmaF_mapping.md).

## Value

Updated `input_list` with `$map$ln_sigma_dmr`.
