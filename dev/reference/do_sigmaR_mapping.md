# Map recruitment variability (sigmaR) parameters

Builds the map for `ln_sigmaR` `[2 x n_pop x n_regions]`, where index 1
is the initial period and index 2 the annual period. Non-natal regions
of a population are turned off when
`rec_region_prop_spec = "no_dispersal"` and `n_pop > 1`.

## Usage

``` r
do_sigmaR_mapping(input_list, sigmaR_spec)
```

## Arguments

- input_list:

  Input list with `$data`, `$par` and `$map`.

- sigmaR_spec:

  How `ln_sigmaR` is estimated. Options:

  - `"est_all"`: Estimated by period, population and region

  - `"est_shared_r"`: Estimated by period and population, shared across
    regions

  - `"est_shared_all"`: One value for everything

  - `"fix_early_est_late"`: Initial period fixed, annual period
    estimated by population and region

  - `"fix"`: All values fixed

## Value

Updated `input_list` with `$map$ln_sigmaR`.
