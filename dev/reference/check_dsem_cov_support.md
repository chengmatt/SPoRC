# Check covariate values against their family

Helper function that stops setup when a covariate has a value its family
cannot produce.

## Usage

``` r
check_dsem_cov_support(y, family, name)
```

## Arguments

- y:

  Observations, with `NA` for missing years.

- family:

  Code of the covariate family.

- name:

  Covariate name for the message.

## Value

`invisible(NULL)`.
