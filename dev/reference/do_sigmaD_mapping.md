# Map discard observation error (sigmaD) parameters

Builds the map for `ln_sigmaD`
`[n_regions x n_years x n_seas x n_fish_fleets]`, the log-scale standard
deviation of the aggregated discard observations.

## Usage

``` r
do_sigmaD_mapping(input_list, sigmaD_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigmaD_spec:

  How `ln_sigmaD` is estimated, with the same options as `sigmaC_spec`
  in
  [`do_sigmaC_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sigmaC_mapping.md).

## Value

Updated `input_list` with `$map$ln_sigmaD`.
