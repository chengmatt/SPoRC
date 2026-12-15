# Pack dsem covariate observations for OSA residuals

Collects the observed cells of every covariate observed with error into
one vector per family type, so they can be passed to
[`OBS`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html). Families are
packed separately because `oneStepPredict` uses one support and range
for all observations in a call.

## Usage

``` r
pack_dsem_cov_osa(dsem_cov_obs, dsem_cov_family, family = "continuous")
```

## Arguments

- dsem_cov_obs:

  Covariate observations `[grid year x covariate]`, `NA` in years a
  covariate is not observed.

- dsem_cov_family:

  Family code of each covariate.

- family:

  Family type to pack (default = `"continuous"`). Options:

  - `"continuous"`: Normal, gamma, normal with a fixed sd, and lognormal

  - `"bernoulli"`: Bernoulli

  - `"poisson"`: Poisson

  - `"tweedie"`: Tweedie

## Value

A list with `vec` (the observations) and `map` (the grid year and
covariate of each), or `NULL` when no covariate is in the requested
family type.
