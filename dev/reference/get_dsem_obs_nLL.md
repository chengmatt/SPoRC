# Negative log likelihood of dsem covariate observations

The grid cells are passed through the inverse link to get the mean, and
the family's density is evaluated about that mean.

## Usage

``` r
get_dsem_obs_nLL(
  y,
  x,
  family,
  link,
  obs_sd,
  tweedie_p,
  fixed_sd = NULL,
  keep = 1
)
```

## Arguments

- y:

  Observed values (no `NA`).

- x:

  Grid cells in the observed years, on the link scale.

- family:

  Observation family. Options:

  - `0`: Fixed, no density

  - `1`: Normal, estimated sd

  - `2`: Bernoulli

  - `3`: Poisson

  - `4`: Gamma, with shape \\1/CV^2\\

  - `5`: Normal, known sd for each observation (`fixed_sd`)

  - `6`: Lognormal, with the mean as its median

  - `7`: Tweedie

- link:

  Link code, as in
  [`get_dsem_cov_mean`](https://chengmatt.github.io/SPoRC/dev/reference/get_dsem_cov_mean.md).

- obs_sd:

  Observation sd (normal), CV (gamma), log-scale sd (lognormal) or
  dispersion (Tweedie). Unused otherwise.

- tweedie_p:

  Tweedie power, in (1, 2). Unused otherwise.

- fixed_sd:

  Known sd of each observation, for family `5` (default = `NULL`).

- keep:

  OSA residual indicator for each observation (default = `1`, every
  observation used). Zero for observations not yet reached by
  one-step-ahead residuals.

## Value

Negative log likelihood (scalar).
