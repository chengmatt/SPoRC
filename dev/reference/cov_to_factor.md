# Convert an index covariance matrix to common-factor parameters

A multivariate normal index covariance cannot be drawn one year at a
time and does not extend past the years it covers. This decomposes it
into a marginal sd and one common factor, \\obs_t = pred_t + d_t
(\lambda_t u + \sqrt{1 - \lambda_t^2} e_t)\\, with \\u\\ shared across
years and \\e_t\\ independent. Projection years past the covariance use
the mean \\d\\ and \\\lambda\\ with the same \\u\\.

## Usage

``` r
cov_to_factor(cov_mat)
```

## Arguments

- cov_mat:

  Covariance matrix over a fleet's observations.

## Value

List with `d` (marginal sd of each observation) and `lambda` (factor
loading of each observation, between -1 and 1).
