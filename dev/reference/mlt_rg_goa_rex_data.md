# GOA rex sole bridge data (Model 25.1)

A data list containing inputs for the 2025 Gulf of Alaska rex sole
assessment (Model 25.1), which has two regions with growth estimated
separately in each, survey conditional age-at-length, and an ageing
error matrix. The assessment's report quantities (`$ss3`) and maximum
likelihood estimates (`$mle`) are also included, which are used in the
rex sole regression test to evaluate SPoRC at the assessment's
estimates. Built by `dev/rex_bridge/R/build_rex_data.R` from Carey
McGilliard's goa_rex repository.

## Usage

``` r
mlt_rg_goa_rex_data
```

## Format

A named list of observation arrays, biological inputs, the assessment's
configuration, `$mle` (parameter values) and `$ss3` (report quantities:
numbers at age, spawning biomass, recruitment, total biomass, catch,
indices, growth tables, age-length keys, selectivity, one block of
conditional age-at-length expected values, likelihood components).

## Source

<https://github.com/careymcgilliard/goa_rex>
