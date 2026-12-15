# Map population-specific discard observation error parameters

Builds the map for `ln_sigmaD_pop`
`[n_pop x n_regions x n_years x n_seas x n_fish_fleets]`, the log-scale
standard deviation of the population-specific discard observations.

## Usage

``` r
do_sigmaD_pop_mapping(input_list, sigmaD_pop_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigmaD_pop_spec:

  How `ln_sigmaD_pop` is estimated, with the same options as
  `sigmaC_pop_spec` in
  [`do_sigmaC_pop_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sigmaC_pop_mapping.md).

## Value

Updated `input_list` with `$map$ln_sigmaD_pop`.
