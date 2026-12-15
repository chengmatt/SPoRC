# Map the AR1 correlation of recruitment deviations

Builds the map for `RecDevs_rho` `[n_pop x n_regions]`. All values are
turned off unless `RecDevs_model = "ar1"`.

## Usage

``` r
do_RecDevs_rho_mapping(input_list, RecDevs_rho_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- RecDevs_rho_spec:

  How `RecDevs_rho` is estimated. Options: `"est_all"`,
  `"est_shared_pop"`, `"est_shared_r"`, `"est_shared_pop_r"` or `"fix"`.

## Value

Updated `input_list` with `$map$RecDevs_rho`.
