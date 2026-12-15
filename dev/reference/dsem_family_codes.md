# Get covariate family and link codes

Helper functions with the codes of the covariate families (fixed `0`,
gaussian or normal `1`, bernoulli or binomial `2`, poisson `3`, gamma
`4`, gaussian_fixed_sd `5`, lognormal `6`, tweedie `7`) and links
(identity `0`, log `1`, logit `2`, cloglog `3`). `dsem_default_link`
gives each family its usual link, except the gamma, which gets the log
rather than the inverse.

## Usage

``` r
dsem_family_codes()

dsem_link_codes()

dsem_default_link(family)
```

## Arguments

- family:

  Code of the covariate family, for `dsem_default_link`.

## Value

Named integer vector, or one link code.
