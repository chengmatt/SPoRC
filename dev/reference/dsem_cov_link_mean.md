# Get the starting mean of a covariate on its link scale

Helper function that returns the observed mean through the link (the
mean itself under the identity, its log under the log link, and its
logit or complementary log-log under those, after keeping the mean
between 0.02 and 0.98). A lognormal uses the mean log instead.

## Usage

``` r
dsem_cov_link_mean(y, family, link)
```

## Arguments

- y:

  Observations, with `NA` for missing years.

- family:

  Code of the covariate family.

- link:

  Code of the link.

## Value

Scalar, `0` when nothing is observed or the value is not finite.
