# Simulate from a logistic-normal distribution

Draws one composition from a logistic-normal distribution, using the
additive log-ratio with the last bin as the reference, so the mean of
the underlying multivariate normal is \\\log(p_k / p_K)\\. The draw is
transformed back so it sums to 1.

## Usage

``` r
rlogistnormal(exp, pars, comp_like, n_sexes, ISS = NULL)
```

## Arguments

- exp:

  Expected proportions, positive and summing to 1. The last bin is the
  reference bin.

- pars:

  Covariance parameters, depending on `comp_like`:

  - `2`, `5`: `pars[1]`, the sd

  - `3`, `6`: `pars[1]`, the sd, and `pars[2]`, the AR1 correlation
    across bins

  - `4`, `7`: `pars[1]`, the sd, `pars[2]`, the AR1 correlation across
    bins, and `pars[3]`, the constant correlation across sexes

- comp_like:

  Covariance structure. Options:

  - `2`: Independent bins

  - `3`: AR1 across bins

  - `4`: AR1 across bins and a constant correlation across sexes

  - `5`, `6`, `7`: As `2` to `4`, with the variance divided by `ISS`

- n_sexes:

  Number of sexes. Only used under `comp_like = 4` or `7`.

- ISS:

  Input sample size, which divides the variance under `comp_like = 5` to
  `7` (default = `NULL`). Required under those forms.

## Value

Numeric vector of proportions summing to 1, the same length as `exp`.
