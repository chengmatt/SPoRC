# Poisson log likelihood for non-integer counts

Returns \\-\lambda + x \log \lambda - \log \Gamma(x+1)\\, the Poisson
log likelihood with `lgamma` in place of the factorial, so non-integer
counts are allowed.

## Usage

``` r
dpois_noint(x, pred, give_log = TRUE)
```

## Arguments

- x:

  Observed count (can be non-integer).

- pred:

  Predicted mean, \\\lambda \> 0\\.

- give_log:

  Whether to return the log likelihood (default = `TRUE`).

## Value

The log likelihood (or the likelihood when `give_log = FALSE`).
