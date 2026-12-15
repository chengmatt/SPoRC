# Map the AR1 correlation of fishing mortality deviations

Builds the map for `Fdev_rho` `[n_regions x n_seas x n_fish_fleets]`.
All values are turned off unless `Fdev_model = "ar1"`.

## Usage

``` r
do_Fdev_rho_mapping(input_list, Fdev_rho_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- Fdev_rho_spec:

  How `Fdev_rho` is estimated, with the same options as `sigmaF_spec` in
  [`do_sigmaF_mapping`](https://chengmatt.github.io/SPoRC/dev/reference/do_sigmaF_mapping.md).

## Value

Updated `input_list` with `$map$Fdev_rho`.
