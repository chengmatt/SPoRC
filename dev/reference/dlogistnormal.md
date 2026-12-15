# Logistic normal log likelihood

Applies the additive log ratio transformation to the observed and
predicted compositions, with the last bin as the reference, and
evaluates a multivariate normal density on the \\K - 1\\ log ratios.

## Usage

``` r
dlogistnormal(obs, pred, Sigma, give_log = TRUE, jacobian = FALSE)
```

## Arguments

- obs:

  Observed composition, length \\K\\.

- pred:

  Predicted composition, length \\K\\. Need not sum to one, since the
  log ratios cancel any common scaling.

- Sigma:

  Covariance matrix of the log ratios `[(K - 1) x (K - 1)]`.

- give_log:

  Whether to return the log likelihood (default = `TRUE`).

- jacobian:

  Whether to subtract \\\sum \log x_k\\, which gives a density on the
  composition rather than on the log ratios (default = `FALSE`).

## Value

The log likelihood (or the likelihood when `give_log = FALSE`).
