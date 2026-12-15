# Negative binomial log likelihood for non-integer counts

Negative binomial parameterized by its mean \\\mu\\ and excess variance
\\\sigma^2 - \mu\\, with size \\k = \mu^2 / (\sigma^2 - \mu)\\.
Non-integer counts are allowed.

## Usage

``` r
dnbinom_robust_noint(x, log_mu, log_var_minus_mu, give_log = TRUE)
```

## Arguments

- x:

  Observed count (can be non-integer).

- log_mu:

  Mean, log scale.

- log_var_minus_mu:

  Excess variance \\\sigma^2 - \mu\\, log scale.

- give_log:

  Whether to return the log likelihood (default = `TRUE`).

## Value

The log likelihood (or the likelihood when `give_log = FALSE`).
