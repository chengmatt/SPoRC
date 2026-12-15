# Mean of a dsem covariate observation

Applies the inverse link to the grid cells.

## Usage

``` r
get_dsem_cov_mean(x, link)
```

## Arguments

- x:

  Grid cells, on the link scale.

- link:

  Link function. Options:

  - `0`: Identity

  - `1`: Log

  - `2`: Logit

  - `3`: Complementary log-log

## Value

The mean of the observation, on the observed scale.
