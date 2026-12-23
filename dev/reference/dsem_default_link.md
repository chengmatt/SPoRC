# Get the usual link of a covariate family

Helper function that gives each covariate family its usual link, except
the gamma, which gets the log rather than the inverse.

## Usage

``` r
dsem_default_link(family)
```

## Arguments

- family:

  Code of the covariate family (fixed `0`, gaussian or normal `1`,
  bernoulli or binomial `2`, poisson `3`, gamma `4`, gaussian_fixed_sd
  `5`, lognormal `6`, tweedie `7`).

## Value

Link code (identity `0`, log `1`, logit `2`, cloglog `3`).
